#!/usr/bin/env python3
"""Verify the certificates in this folder (see README.md):  python3 certificates/verify.py --help"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from certificate_verifier.cli import main  # noqa: E402

sys.exit(main())
