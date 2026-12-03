#!/usr/bin/env python3
"""Run the live-dust example without replacing the supplied reference products."""
import argparse
import os
from pathlib import Path
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mochii-root', type=Path, required=True,
                        help='MoCHII installation containing MoCHII.x, data/, and SEDust/data/')
    parser.add_argument('--mocafe', type=Path, default=Path('../../MoCafe.x'))
    parser.add_argument('--mochii-launcher', default='mpirun')
    parser.add_argument('--mocafe-launcher', default=None,
                        help='Optional launcher; default is direct single-rank execution')
    parser.add_argument('--ranks', type=int, default=4)
    parser.add_argument('--output', type=Path, default=Path('run_results'))
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    mochii = (args.mochii_root.expanduser().resolve() / 'MoCHII.x')
    mocafe = (root / args.mocafe).resolve()
    output = (root / args.output).resolve()
    if args.ranks < 1:
        parser.error('--ranks must be positive')
    if not mochii.is_file() or not mocafe.is_file():
        parser.error('Both simulation executables must exist')
    output.mkdir(parents=True, exist_ok=False)
    table = root / 'original/kext_D03.dat'
    gas = (root / 'mochii_live.in').read_text().replace('../original/kext_D03.dat', str(table))
    image = (root / 'hbeta.in').read_text().replace('original/kext_D03.dat', str(table))
    image = image.replace('results/live_emis.h5', 'live_emis.h5').replace('results/hbeta.h5', 'hbeta.h5')
    (output / 'mochii_live.in').write_text(gas)
    (output / 'hbeta.in').write_text(image)
    image_command = [str(mocafe), 'hbeta.in']
    if args.mocafe_launcher:
        image_command = [args.mocafe_launcher, '-np', '1'] + image_command
    commands = [
        ('mochii', [args.mochii_launcher, '-np', str(args.ranks), str(mochii), 'mochii_live.in'], 600),
        ('mocafe', image_command, 180),
    ]
    for name, command, timeout in commands:
        print(f'Running {name}: {command}', flush=True)
        with (output / f'{name}.log').open('w') as log:
            subprocess.run(command, cwd=output, stdout=log, stderr=subprocess.STDOUT,
                           env=dict(os.environ, OMP_NUM_THREADS='1'), timeout=timeout, check=True)
    import nbformat
    from nbclient import NotebookClient
    notebook = nbformat.read(root / 'hbeta_live.ipynb', as_version=4)
    for cell in notebook.cells:
        if cell.cell_type == 'code':
            cell.source = cell.source.replace('RESULTS = ROOT / "results"', 'RESULTS = ROOT')
            cell.outputs = []
            cell.execution_count = None
    NotebookClient(notebook, timeout=180, kernel_name='python3',
                   resources={'metadata': {'path': str(output)}}).execute()
    nbformat.write(notebook, output / 'hbeta_live.ipynb')
    print(f'Completed results and executed notebook: {output}')


if __name__ == '__main__':
    main()
