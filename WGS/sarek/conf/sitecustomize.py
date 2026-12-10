# Workaround for Alpine compute nodes (seen from 2026-10-22): localhost:25 accepts a
# TCP connection but never sends the SMTP greeting. pyflow (used by Manta and Strelka)
# probes the local SMTP server at startup with no timeout, so it hangs forever.
# Python imports this file automatically when its directory is on PYTHONPATH; it makes
# the probe fail immediately, so pyflow just carries on without email notifications.
import smtplib


class _NoSMTP(object):
    def __init__(self, *args, **kwargs):
        raise smtplib.SMTPConnectError(421, 'local SMTP disabled (Alpine workaround)')


smtplib.SMTP = _NoSMTP
