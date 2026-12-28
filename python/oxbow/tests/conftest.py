import os
import pathlib

import pytest

# The remote tests reach servers whose roots some system bundles lack (macOS's
# /etc/ssl/cert.pem has no "SSL.com TLS ECC Root CA 2022", which UCSC chains
# to); certifi's bundle has them. Set before any SSL context is made.
try:
    import certifi

    os.environ.setdefault("SSL_CERT_FILE", certifi.where())
except ImportError:
    pass


@pytest.fixture(scope="session")
def fixtures() -> pathlib.Path:
    return pathlib.Path(__file__).resolve().parents[3] / "fixtures"
