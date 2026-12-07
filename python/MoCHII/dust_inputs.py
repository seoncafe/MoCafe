#!/usr/bin/env python3
"""Transfer the dust inputs of a MoCHII solve into a MoCafe namelist fragment.

MoCafe assigns the dust of MoCHII line images by the rules of the solve, from
the same keys; this helper copies their resolved values.

Only scalar literals are accepted for the transferred fields. Defaults are read
from the original checkout's src/define.f90, rather than assumed from MoCafe.
The fragment contains no source selection, observer controls, or output paths.
"""
import argparse
import math
from pathlib import Path
import re
import sys

FIELDS = {
    'grid_type', 'amr_type', 'amr_file', 'clump_input_file', 'rmax', 'rmin',
    'distance_unit', 'xhi_init', 'relative_dgr', 'z_global', 'z_ref', 'f_ion_dust',
    'f_pah', 'f_ion_pah', 'dust_model', 'sed_data_dir', 'sed_kext',
    'sed_nt', 'sed_tlo', 'sed_thi', 'sed_dl07_sdindex', 'sed_dl07_uisrf',
    'ion_add_dust', 'dust_density_law', 'ion_dust_kext', 'lambda_ref',
    'cext_dust', 'taumax', 'tauhomo',
}
ASSIGNMENT = re.compile(r'(?i)(?:par\s*%\s*)?\b([a-z][a-z0-9_]*)\s*(\([^=]*?\))?\s*=')
NUMBER = re.compile(r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[edED][+-]?\d+)?(?:_[A-Za-z0-9]+)?\Z')


def clean_text(text: str) -> tuple:
    """Remove comments, preserving offsets; mask quoted text in a second copy."""
    clean, masked = list(text), list(text)
    i = 0
    while i < len(text):
        if text[i] in "'\"":
            quote, start = text[i], i
            i += 1
            while i < len(text):
                if text[i] == quote:
                    if i + 1 < len(text) and text[i + 1] == quote:
                        i += 2
                        continue
                    i += 1
                    break
                i += 1
            else:
                raise ValueError('unterminated quoted string')
            masked[start:i] = ' ' * (i - start)
        elif text[i] == '!':
            end = text.find('\n', i)
            if end < 0:
                end = len(text)
            clean[i:end] = masked[i:end] = ' ' * (end - i)
            i = end
        else:
            i += 1
    return ''.join(clean), ''.join(masked)


def scalar(value: str):
    value = value.strip().strip(',').strip()
    if not value:
        raise ValueError('empty scalar assignment')
    if value[0] in "'\"":
        quote = value[0]
        if value[-1] != quote:
            raise ValueError(f'invalid quoted scalar: {value!r}')
        inner = value[1:-1]
        # A lone embedded delimiter would introduce a second literal.
        if quote in inner.replace(quote * 2, ''):
            raise ValueError(f'expected one character literal: {value!r}')
        return inner.replace(quote * 2, quote)
    if value.lower() in ('.true.', '.false.'):
        return value.lower() == '.true.'
    if not NUMBER.fullmatch(value):
        raise ValueError(f'expected a scalar literal, found {value!r}')
    value = re.sub(r'_[A-Za-z0-9]+$', '', value).replace('D', 'e').replace('d', 'e')
    number = float(value)
    if not math.isfinite(number):
        raise ValueError('non-finite scalar')
    return int(value) if re.fullmatch(r'[+-]?\d+', value) else number


def assignments(clean: str, masked: str) -> dict:
    values = {}
    matches = list(ASSIGNMENT.finditer(masked))
    for i, match in enumerate(matches):
        key = match.group(1).lower()
        if key not in FIELDS:
            continue
        if match.group(2):
            raise ValueError(f'{key} must be a scalar')
        end = matches[i + 1].start() if i + 1 < len(matches) else len(clean)
        values[key] = scalar(clean[match.end():end])
    return values


def read_namelist(path: Path) -> dict:
    clean, masked = clean_text(path.read_text())
    group = re.search(r'(?i)&parameters\b', masked)
    if not group:
        raise ValueError(f'{path}: missing &parameters')
    end = masked.find('/', group.end())
    if end < 0:
        raise ValueError(f'{path}: missing closing slash')
    if masked[:group.start()].strip() or masked[end + 1:].strip():
        raise ValueError(f'{path}: expected only one &parameters group')
    body = masked[group.end():end]
    if any(match.group(1).lower() == 'dgr' for match in ASSIGNMENT.finditer(body)):
        raise ValueError(f'{path}: par%DGR was renamed 2026-12-07; use par%relative_DGR, '
                         'the dust-to-gas ratio relative to the grain model of par%cext_dust')
    return assignments(clean[group.end():end], body)


def read_defaults(root: Path) -> dict:
    filename = root / 'src' / 'define.f90'
    clean, masked = clean_text(filename.read_text())
    values = {}
    for line, mask in zip(clean.splitlines(), masked.splitlines()):
        if '::' not in mask:
            continue
        start = mask.index('::') + 2
        values.update(assignments(line[start:], mask[start:]))
    missing = FIELDS - values.keys()
    if missing:
        raise ValueError(f'{filename}: cannot resolve defaults for {", ".join(sorted(missing))}')
    return values


def literal(value) -> str:
    if isinstance(value, bool):
        return '.true.' if value else '.false.'
    if isinstance(value, str):
        if '\n' in value or '\r' in value:
            raise ValueError('multiline character values are unsupported')
        return "'" + value.replace("'", "''") + "'"
    return repr(value)


def resolve_path(value: str, directory: Path, *, directory_path=False, amr=False) -> str:
    path = Path(value)
    if not path.is_absolute():
        path = directory / path
    if amr and '.' not in path.name:
        # Match original io_resolve_filename, including its extension order.
        candidates = [Path(str(path) + ext) for ext in ('.h5', '.fits.gz', '.fits', '.dat')]
        selected = next((candidate for candidate in candidates if candidate.is_file()), None)
        if selected is None:
            raise ValueError(f'cannot resolve original AMR basename: {path}')
        path = selected
    path = path.resolve()
    if not (path.is_dir() if directory_path else path.is_file()):
        raise ValueError(f'original input path does not exist: {path}')
    return str(path)


def transfer(original: Path, root: Path, run_dir: Path) -> str:
    explicit = read_namelist(original)
    values = read_defaults(root)
    values.update(explicit)
    for key in ('grid_type', 'amr_type', 'amr_file', 'clump_input_file', 'distance_unit',
                'dust_model', 'sed_data_dir', 'sed_kext', 'ion_dust_kext', 'dust_density_law'):
        if not isinstance(values[key], str):
            raise ValueError(f'{key} must be a character literal')
    if not isinstance(values['ion_add_dust'], bool):
        raise ValueError('ion_add_dust must be logical')
    for key in ('xhi_init', 'relative_dgr', 'z_global', 'z_ref', 'f_ion_dust', 'f_pah', 'f_ion_pah',
                'lambda_ref', 'cext_dust', 'taumax', 'tauhomo', 'rmax', 'rmin',
                'sed_nt', 'sed_tlo', 'sed_thi', 'sed_dl07_sdindex', 'sed_dl07_uisrf'):
        if isinstance(values[key], bool) or not isinstance(values[key], (int, float)):
            raise ValueError(f'{key} must be numeric')
    for key in ('sed_nt', 'sed_dl07_sdindex'):
        if not isinstance(values[key], int):
            raise ValueError(f'{key} must be an integer literal')
    if values['grid_type'] not in ('car', 'amr', 'clump') or values['amr_type'] != 'generic':
        raise ValueError('only original generic AMR, Cartesian, and clump media are supported')
    if values['dust_density_law'] not in ('none', 'global_dgr', 'from_file', 'laursen09', 'laursen09_live'):
        raise ValueError('unknown dust_density_law')
    for key in ('xhi_init', 'f_ion_dust', 'f_pah', 'f_ion_pah'):
        if not 0 <= values[key] <= 1:
            raise ValueError(f'{key} must lie between zero and one')
    if values['relative_dgr'] < 0 or values['z_global'] < 0 or values['z_ref'] <= 0 or values['lambda_ref'] <= 0:
        raise ValueError('invalid relative_DGR, metallicity, or reference wavelength')
    dusty = values['ion_add_dust']
    output = [
        '! MoCHII dust inputs; paste inside the MoCafe &parameters group.',
        '! Source namelist: ' + str(original),
        '! Default declarations: ' + str(root / 'src' / 'define.f90'),
        '! Original working directory: ' + str(run_dir),
    ]
    result = {
        'grid_type': values['grid_type'], 'distance_unit': values['distance_unit'],
        'dust_density_law': values['dust_density_law'], 'relative_DGR': values['relative_dgr'],
        'xHI_init': values['xhi_init'], 'Z_global': values['z_global'],
        'Z_ref': values['z_ref'], 'f_ion_dust': values['f_ion_dust'],
        'f_pah': values['f_pah'], 'f_ion_pah': values['f_ion_pah'],
        'taumax': values['taumax'], 'tauhomo': values['tauhomo'],
        'ion_add_dust': dusty, 'dust_model': values['dust_model'],
        'lambda_ref': values['lambda_ref'],
    }
    if values['amr_file']:
        result['amr_file'] = resolve_path(values['amr_file'], run_dir, amr=True)
    elif values['grid_type'] == 'amr':
        raise ValueError('original AMR run requires amr_file')
    if values['grid_type'] == 'clump':
        result['rmax'] = values['rmax']
        result['rmin'] = values['rmin']
        if values['clump_input_file']:
            result['clump_input_file'] = resolve_path(values['clump_input_file'], run_dir, amr=True)
    table = values['ion_dust_kext'] if dusty else ''
    if table:
        result['ion_dust_kext'] = resolve_path(table, run_dir)
    else:
        data = values['sed_data_dir']
        result['sed_datadir'] = resolve_path(data, run_dir, directory_path=True) if data else resolve_path(
            'SEDust/data', root, directory_path=True)
        for key in ('sed_nt', 'sed_tlo', 'sed_thi', 'sed_dl07_sdindex', 'sed_dl07_uisrf'):
            result[key] = values[key]
        result['sed_kext'] = resolve_path(values['sed_kext'], run_dir) if values['sed_kext'] else ''
    # An explicit cext_dust replaces the table value in both codes; a value
    # left out of the original input stays out of the fragment.
    if 'cext_dust' in explicit:
        result['cext_dust'] = values['cext_dust']
    output.append('! Defaults used: ' + ', '.join(sorted(FIELDS - explicit.keys())))
    output.extend('par%' + key + ' = ' + literal(value) for key, value in result.items())
    return '\n'.join(output) + '\n'


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('original', type=Path, help='original MoCHII namelist')
    parser.add_argument('--mochii-root', type=Path, required=True,
                        help='original checkout containing src/define.f90 and the executable')
    parser.add_argument('--run-dir', type=Path,
                        help='original launch directory; default: original namelist directory')
    args = parser.parse_args(argv)
    try:
        original = args.original.resolve()
        run_dir = (args.run_dir or original.parent).resolve()
        print(transfer(original, args.mochii_root.resolve(), run_dir), end='')
    except (OSError, ValueError, TypeError) as error:
        parser.exit(2, f'dust_inputs.py: {error}\n')


if __name__ == '__main__':
    main()
