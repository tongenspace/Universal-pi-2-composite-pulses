"""Verify archived IQM jobs and regenerate experimental tables and figures."""
import hashlib
import sys
from pathlib import Path

import nbformat
from jupyter_client import KernelManager
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parent


def verify_archives():
    folders = sorted(p for p in (ROOT / "data/raw/iqm_jobs").iterdir() if p.is_dir())
    if len(folders) != 12:
        raise ValueError(f"Expected 12 job archives, found {len(folders)}")
    for folder in folders:
        checksums = folder / "SHA256SUMS.txt"
        for line in checksums.read_text(encoding="utf-8").splitlines():
            expected, filename = line.split("  ", 1)
            actual = hashlib.sha256((folder / filename).read_bytes()).hexdigest()
            if actual != expected:
                raise ValueError(f"Archive checksum mismatch: {folder.name}/{filename}")


def main():
    verify_archives()
    path = ROOT / "process_iqm_data.ipynb"
    notebook = nbformat.read(path, as_version=4)
    for cell in notebook.cells:
        if cell.cell_type == "code":
            cell.outputs = []
            cell.execution_count = None

    manager = KernelManager(kernel_name="python3")
    manager.kernel_spec.argv = [sys.executable, "-m", "ipykernel_launcher", "-f", "{connection_file}"]
    client = NotebookClient(
        notebook,
        km=manager,
        timeout=3600,
        resources={"metadata": {"path": str(ROOT)}},
        allow_errors=False,
    )
    try:
        client.execute()
    finally:
        if manager.has_kernel:
            manager.shutdown_kernel(now=True)

    notebook.metadata.kernelspec = {
        "display_name": "Python 3",
        "language": "python",
        "name": "python3",
    }
    nbformat.validate(notebook)
    nbformat.write(notebook, path)
    print("Verified all 12 job archives; regenerated processed tables, PDF panels, and per-qubit PNGs.")


if __name__ == "__main__":
    main()
