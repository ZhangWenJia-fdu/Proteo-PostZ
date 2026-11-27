"""Allowlisted staging; never package the source checkout wholesale."""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
from pathlib import Path


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def inventory(root):
    return {p.relative_to(root).as_posix(): {'bytes': p.stat().st_size, 'sha256': sha(p)}
            for p in sorted(root.rglob('*')) if p.is_file()}


def main():
    parser = argparse.ArgumentParser()
    for name in ('repo', 'publish', 'stage', 'baseline', 'evidence'):
        parser.add_argument('--' + name, required=True, type=Path)
    parser.add_argument('--runtime', type=Path, help='Directory containing R-4.5.1 and Rlibs')
    args = parser.parse_args()
    runtime_directory = args.runtime or args.repo / 'portable'
    notice_dir = Path(__file__).with_name('third-party-notices')
    notices = json.loads((notice_dir / 'bootstrap-datepicker-attribution-hashes.json').read_text(encoding='utf-8'))
    notice_files = {row['payload'].removeprefix('portable/'): row for row in notices}
    # Entire frozen Portable R/Rlibs are included, including their licenses.
    # These Inno-generated uninstaller records are not needed to run Portable R.
    # The .dat file embeds the workstation path used when Portable R was installed.
    excluded_install_metadata = {'R-4.5.1/unins000.exe', 'R-4.5.1/unins000.dat'}
    runtime_all = inventory(runtime_directory)
    runtime = {rel: record for rel, record in runtime_all.items()
               if rel not in excluded_install_metadata}
    with args.baseline.open(encoding='utf-8-sig', newline='') as stream:
        records = list(csv.DictReader(stream))
    expected = {}
    for row in records:
        name = row.get('entry', row.get('path', row.get('name', '')))
        if not name:
            name = next(iter(row.values()))
        if '/portable/' in name and row.get('is_directory', row.get('is_dir', 'False')).lower() != 'true':
            rel = name.split('/portable/', 1)[1]
            if rel and not rel.endswith('/') and rel not in excluded_install_metadata:
                expected[rel] = row.get('sha256', row.get('content_sha256', ''))
    if not expected or any(not value for value in expected.values()):
        raise RuntimeError('Frozen baseline inventory schema or hashes not recognized')
    differences = []
    for rel in sorted(set(runtime) | set(expected)):
        actual = runtime.get(rel, {}).get('sha256')
        accepted = {expected.get(rel)}
        if rel in notice_files and notice_files[rel]['original_sha256'] == expected.get(rel):
            accepted.add(notice_files[rel]['with_notice_sha256'])
        if actual not in accepted:
            differences.append({'path': rel, 'expected': expected.get(rel), 'actual': actual})
    (args.evidence / 'runtime-baseline-comparison.json').write_text(json.dumps(
        {'files': len(runtime), 'baseline_files': len(expected), 'differences': differences}, indent=2), encoding='utf-8')
    if differences:
        raise RuntimeError(f'Frozen runtime differs: {len(differences)} files; do not upgrade or repair automatically')
    if args.stage.exists():
        raise RuntimeError('Stage must not already exist')
    args.stage.mkdir(parents=True)
    for directory in ('app', 'docs'):
        shutil.copytree(args.repo / directory, args.stage / directory)
    shutil.copytree(runtime_directory, args.stage / 'portable')
    for rel in excluded_install_metadata:
        (args.stage / 'portable' / rel).unlink(missing_ok=True)
    shutil.copytree(args.publish, args.stage / 'desktop')
    (args.stage / 'installer').mkdir()
    shutil.copy2(args.repo / 'installer/README.md', args.stage / 'installer/README.md')
    for name in ('run_app.R', 'check_dependencies.R', 'check_dependencies_fast.R',
                 'README.md', 'RELEASE_NOTES_v2.2.1.md', 'README_ML_parameters_v2.1.0_Bilingual.txt'):
        shutil.copy2(args.repo / name, args.stage / name)
    staged_runtime = inventory(args.stage / 'portable')
    if runtime != staged_runtime:
        raise RuntimeError('Staged runtime copy did not match verified source')
    prepatched = {rel for rel, row in notice_files.items()
                  if staged_runtime[rel]['sha256'] == row['with_notice_sha256']}
    if prepatched and prepatched != set(notice_files):
        raise RuntimeError('The input contains a partial bootstrap-datepicker notice update')
    if not prepatched:
        patch = (notice_dir / 'bootstrap-datepicker-attribution.patch').resolve()
        command = ['git', '-c', 'core.autocrlf=false', 'apply']
        subprocess.run([*command, '--check', str(patch)], cwd=args.stage, check=True)
        subprocess.run([*command, str(patch)], cwd=args.stage, check=True)
    for rel, row in notice_files.items():
        if sha(args.stage / 'portable' / rel) != row['with_notice_sha256']:
            raise RuntimeError(f'Unexpected bootstrap-datepicker bytes: {rel}')
    files = inventory(args.stage)
    prohibited = {'.git', 'share', 'logs', 'outputs', 'obj', 'bin-cache'}
    for name in files:
        # R packages legitimately contain bin/ and embedded package data.
        if not name.startswith('portable/') and (set(Path(name).parts) & prohibited or name.endswith(('.log', '.pdb', '.rds'))):
            raise RuntimeError(f'Unexpected staging file: {name}')
    (args.evidence / 'staging-files.json').write_text(json.dumps(files, indent=2), encoding='utf-8')
    (args.evidence / 'runtime-files.json').write_text(json.dumps(runtime, indent=2), encoding='utf-8')
    print(f'Staged {len(files)} files, including {len(runtime)} Portable R/Rlibs files '
          f'with verified hashes and {len(notice_files)} bootstrap-datepicker notices')


if __name__ == '__main__':
    main()
