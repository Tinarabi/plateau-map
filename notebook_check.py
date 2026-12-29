"""Run notebook cells in sequence without a server."""
from ipykernel.inprocess.manager import InProcessKernelManager
from pathlib import Path
import json

manager=InProcessKernelManager()
manager.start_kernel()
try:
    cells=json.loads(Path('annotations.ipynb').read_text())['cells']
    for cell in cells:
        if cell['cell_type']=='code':
            manager.kernel.shell.run_cell(''.join(cell['source'])).raise_error()
finally:
    manager.shutdown_kernel()
