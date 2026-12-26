"""Allowlisted staging; never package the source checkout wholesale."""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import zipfile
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
    parser.add_argument('--ora-bundles', type=Path, help='Optional directory containing verified ORA resource bundle ZIPs')
    parser.add_argument('--proxy-archive', required=True, type=Path, help='Pinned CRAN proxy 0.4-29 Windows R 4.5 binary')
    args = parser.parse_args()
    runtime_directory = (args.runtime or args.repo / 'portable').resolve()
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
    archive_hash = sha(args.proxy_archive)
    if archive_hash != '7c6d8015d71e2bc2c4c3797d5f141e7ebb75376e469a5cf4f4db77fb77667b51':
        raise RuntimeError('V2.3.0 requires the verified CRAN proxy 0.4-29 Windows R 4.5 binary archive')
    if args.stage.exists():
        raise RuntimeError('Stage must not already exist')
    documents = (
        'run_app.R',
        'check_dependencies.R',
        'check_dependencies_fast.R',
        'README.md',
        'RELEASE_NOTES_v2.3.0.md',
        'DEPENDENCIES_v2.3.0.md',
        'LICENSE.md',
        'docs/README_ProteoPostZ_v2.3.0_中文说明.txt',
        'docs/README_ProteoPostZ_v2.3.0_English.txt',
        'README_Time-course_parameters_v2.3.0_Bilingual.txt',
        'README_Protein_Explorer_parameters_v2.3.0_Bilingual.txt',
        'README_ML_parameters_v2.3.0_Bilingual.txt',
        'docs/INSTALL_UNINSTALL.md',
        'docs/SETUP_INFORMATION.txt',
        'docs/SOFTWARE_LICENSE.md',
        'docs/THIRD_PARTY_NOTICES.md',
        'docs/THIRD_PARTY_NOTICE_ADDENDUM.md',
        'docs/SOURCE_AVAILABILITY.md',
        'docs/R_PACKAGE_LICENSE_INVENTORY.tsv',
    )
    for name in documents:
        if not (args.repo / name).is_file():
            raise FileNotFoundError(name)
    args.stage.mkdir(parents=True)
    for name in documents:
        target = args.stage / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(args.repo / name, target)
    for directory in ('app', 'docs/licenses'):
        shutil.copytree(args.repo / directory, args.stage / directory)

    def omit_baseline_proxy(directory, names):
        return {'proxy'} if Path(directory) == runtime_directory / 'Rlibs' else set()

    shutil.copytree(runtime_directory, args.stage / 'portable', ignore=omit_baseline_proxy)
    with zipfile.ZipFile(args.proxy_archive) as archive:
        if any(not entry.filename.startswith('proxy/') or '..' in Path(entry.filename).parts for entry in archive.infolist()):
            raise RuntimeError('Unexpected path in verified proxy package')
        archive.extractall(args.stage / 'portable/Rlibs')
    for rel in excluded_install_metadata:
        (args.stage / 'portable' / rel).unlink(missing_ok=True)
    shutil.copytree(args.publish, args.stage / 'desktop')
    (args.stage / 'installer').mkdir()
    shutil.copy2(args.repo / 'installer/README.md', args.stage / 'installer/README.md')
    if args.ora_bundles:
        ora_src = args.ora_bundles.resolve()
        if not ora_src.is_dir():
            raise RuntimeError(f'ORA bundles directory not found: {ora_src}')
        ora_dst = args.stage / 'resources' / 'ora'
        ora_dst.mkdir(parents=True, exist_ok=True)
        for z in sorted(ora_src.glob('*.zip')):
            shutil.copy2(z, ora_dst / z.name)
        idx = ora_src / 'bundle-index.json'
        if idx.exists():
            shutil.copy2(idx, ora_dst / 'bundle-index.json')
    staged_runtime = inventory(args.stage / 'portable')
    baseline_retained = {name: value for name, value in runtime.items() if not name.startswith('Rlibs/proxy/')}
    staged_retained = {name: value for name, value in staged_runtime.items() if not name.startswith('Rlibs/proxy/')}
    if baseline_retained != staged_retained:
        raise RuntimeError('Staged runtime copy did not match verified source')
    override = {name: value for name, value in staged_runtime.items() if name.startswith('Rlibs/proxy/')}
    (args.evidence / 'runtime-proxy-overlay.json').write_text(json.dumps(
        {'archive_sha256': archive_hash, 'files': override}, indent=2), encoding='utf-8')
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
    print(f'Staged {len(files)} files, including {len(staged_runtime)} Portable R/Rlibs files '
          f'with the verified proxy overlay and {len(notice_files)} bootstrap-datepicker notices')


if __name__ == '__main__':
    main()
