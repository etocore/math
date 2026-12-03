"""Command-line verifier. Exit 0 = accepted; exit 2 = rejected or unreadable."""
import argparse
import json
import sys

from .checker import CertificateError, read_certificate, verify_certificate


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", help="path to a version-1 JSON certificate")
    args = parser.parse_args()
    try:
        report = verify_certificate(read_certificate(args.certificate))
    except (CertificateError, OSError) as exc:
        print(json.dumps({"status": "rejected", "reason": str(exc)}), file=sys.stderr)
        return 2
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
