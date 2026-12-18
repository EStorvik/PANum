"""pytest configuration file for PANum tests."""

import os
import sys

# Work around MPI/OFI finalization errors on macOS. Must run before panum
# is imported.
if sys.platform == "darwin":
    os.environ.setdefault("FI_PROVIDER", "tcp")
    os.environ.setdefault("MPICH_OFI_STARTUP_CONNECT", "0")
