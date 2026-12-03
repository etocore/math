"""Spectral Witness: independently checkable, conditional spectral certificates."""
from .checker import CertificateError, read_certificate, verify_certificate

__all__ = ["CertificateError", "read_certificate", "verify_certificate"]
