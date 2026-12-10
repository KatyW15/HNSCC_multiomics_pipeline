#!/usr/bin/env python3
"""OncoKB step 2 of 3: annotate the de-identified query files with MSK's oncokb-annotator.

    python3 oncokb_run.py --annotator <oncokb-annotator dir> [--token-file ~/.oncokb_token] check
    python3 oncokb_run.py --annotator <dir> maf <query/mutations.maf> <annotated.maf>
    python3 oncokb_run.py --annotator <dir> cna <query/cna.tsv> <annotated.tsv>
    python3 oncokb_run.py --annotator <dir> genes <cancerGeneList.txt>     # OncoKB gene list (no patient data sent)

Why a wrapper instead of calling MafAnnotator.py / CnaAnnotator.py directly:
  * the token is read from a file (chmod 600) and never appears on a command line, where other users on a shared
    node could see it with `ps`;
  * the annotator's own token check (GET /api/v1/tokens/<token>) now returns 401/403 for valid tokens (seen
    2026-12-02 with oncokb-annotator v4.1.0), which makes it exit before annotating. It is replaced by a test
    lookup of BRAF V600E (public example, no patient data) that fails clearly if the token is wrong.

Fixed settings: tumor type HNSC (OncoTree), reference genome GRCh38, mutations looked up by genomic change
(chromosome, position, alleles; OncoKB names the protein change on its own transcripts via Genome Nexus).
Only amplifications and deep deletions are sent for copy number (OncoKB does not curate gains/losses).
"""
import argparse
import os
import stat
import sys

TUMOR_TYPE = "HNSC"
GENOME = "GRCh38"
BASE_URL = "https://www.oncokb.org"


def read_token(path):
    path = os.path.expanduser(path)
    if not os.path.isfile(path):
        sys.exit("ERROR: token file %s not found. Put the OncoKB API token there and run chmod 600 on it." % path)
    mode = stat.S_IMODE(os.stat(path).st_mode)
    if mode & 0o077:
        sys.exit("ERROR: %s is readable by others (mode %o); run: chmod 600 %s" % (path, mode, path))
    token = open(path).read().strip()
    if not token:
        sys.exit("ERROR: %s is empty" % path)
    return token


def test_lookup(token):
    import requests
    r = requests.get(BASE_URL + "/api/v1/annotate/mutations/byProteinChange",
                     params={"hugoSymbol": "BRAF", "alteration": "V600E", "tumorType": "MEL"},
                     headers={"Authorization": "Bearer " + token}, timeout=60)
    if r.status_code != 200:
        sys.exit("ERROR: OncoKB test lookup failed (HTTP %d). Check the token (expired or mistyped? the 2026-12 token expires ~2027-03-18; renew at oncokb.org)." % r.status_code)
    oncogenic = r.json().get("oncogenic")
    if oncogenic != "Oncogenic":
        sys.exit("ERROR: OncoKB test lookup returned an unexpected answer (BRAF V600E oncogenic=%r)." % oncogenic)
    info = requests.get(BASE_URL + "/api/v1/info", timeout=60).json()
    dv = info.get("dataVersion", {})
    print("OncoKB token OK; data version %s (%s); test lookup BRAF V600E = %s"
          % (dv.get("version"), dv.get("date"), oncogenic))
    return dv


def common_args(inp, out, token):
    return dict(help=False, input_file=inp, output_file=out, previous_result_file="", input_clinical_file="",
                sample_ids_filter="", default_cancer_type=TUMOR_TYPE, oncokb_api_url="",
                oncokb_api_bearer_token=token, include_descriptions=False)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--annotator", required=True, help="oncokb-annotator folder (pinned version)")
    p.add_argument("--token-file", default="~/.oncokb_token")
    p.add_argument("what", choices=["check", "maf", "cna", "genes"])
    p.add_argument("input", nargs="?")
    p.add_argument("output", nargs="?")
    a = p.parse_args()
    if a.what in ("maf", "cna") and (not a.input or not a.output):
        p.error("maf/cna need an input and an output file")
    if a.what == "genes" and not a.input:
        p.error("genes needs an output file")

    sys.path.insert(0, os.path.abspath(a.annotator))
    token = read_token(a.token_file)
    dv = test_lookup(token)
    if a.what == "check":
        return
    if a.what == "genes":
        import requests
        r = requests.get(BASE_URL + "/api/v1/utils/cancerGeneList.txt",
                         headers={"Authorization": "Bearer " + token}, timeout=120)
        if r.status_code != 200 or not r.text.startswith("Hugo Symbol"):
            sys.exit("ERROR: could not download the OncoKB cancer gene list (HTTP %d)" % r.status_code)
        with open(a.input, "w") as f:
            f.write(r.text)
        print("wrote %s (%d genes)" % (a.input, r.text.count("\n") - 1))
        return

    if a.what == "maf":
        import MafAnnotator as mod
        argv = argparse.Namespace(annotate_hotspots=False, cancer_hotspots_base_url="",
                                  query_type="Genomic_Change", default_reference_genome=GENOME,
                                  **common_args(a.input, a.output, token))
    else:
        import CnaAnnotator as mod
        argv = argparse.Namespace(annotate_gain_loss=False, cna_file_format="individual",
                                  **common_args(a.input, a.output, token))
    mod.validate_oncokb_token = lambda: None   # replaced by test_lookup() above (see module docstring)
    mod.main(argv)
    if not os.path.isfile(a.output) or os.path.getsize(a.output) == 0:
        sys.exit("ERROR: annotator wrote no output to %s" % a.output)
    with open(a.output + ".version", "w") as f:
        f.write("oncokb_data_version\t%s\noncokb_data_date\t%s\ntumor_type\t%s\nreference_genome\t%s\n"
                % (dv.get("version"), dv.get("date"), TUMOR_TYPE, GENOME))


if __name__ == "__main__":
    main()
