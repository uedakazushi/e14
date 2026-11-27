#!/usr/bin/env python3
"""Restore the current e14 verification inputs and certificates.

Only the Python standard library is required.  Every archive, expanded
payload, current input hash, and named-generator binding is checked before
any output file is written.  Existing identical files are kept; differing
files are never overwritten.  This checks the stored assets' integrity,
not the mathematical rank certificates themselves.
"""

import argparse
import gzip
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import sys


DEFAULT_MANIFEST = Path(__file__).resolve().parents[1] / 'certificates' / 'manifest.json'
SCHEMA = 'e14-current-certificates-v1'


def digest(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def confined_path(root, name):
    require(isinstance(name, str) and bool(name), 'Missing relative file name')
    relative = PurePosixPath(name)
    require(not relative.is_absolute() and '..' not in relative.parts
            and relative.as_posix() == name and relative.parts,
            'Invalid relative file name: ' + name)
    target = root.joinpath(*relative.parts)
    require(target.resolve().is_relative_to(root.resolve()),
            'File resolves outside its directory: ' + name)
    return target


def restore(manifest_path, output_dir):
    manifest_path = Path(manifest_path).resolve()
    output_dir = Path(output_dir).resolve()
    manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
    require(manifest.get('schema') == SCHEMA, 'Unsupported manifest schema')
    entries = manifest.get('artifacts')
    require(isinstance(entries, list) and bool(entries), 'No artifacts in manifest')
    binding = manifest.get('generator_table_binding')
    require(isinstance(binding, dict) and binding.get('schema') ==
            'e14-exact-named-generators-v1', 'Missing named-generator binding')
    require(re.fullmatch(r'[0-9a-f]{64}', binding.get('sha256', '')) is not None,
            'Invalid named-generator binding hash')

    payloads, file_hashes, references, archives = {}, {}, {}, set()
    compressed_bytes = 0
    for entry in entries:
        name, archive_name = entry['file'], entry['archive']
        require(name not in payloads, 'Duplicate expanded file: ' + name)
        require(archive_name not in archives, 'Duplicate archive: ' + archive_name)
        archives.add(archive_name)
        confined_path(output_dir, name)
        archive_path = confined_path(manifest_path.parent, archive_name)
        for key in ('compressed_sha256', 'sha256'):
            require(re.fullmatch(r'[0-9a-f]{64}', entry.get(key, '')) is not None,
                    'Invalid ' + key + ': ' + name)
        compressed = archive_path.read_bytes()
        require(len(compressed) == entry['compressed_bytes'],
                'Compressed size mismatch: ' + name)
        require(digest(compressed) == entry['compressed_sha256'],
                'Compressed SHA256 mismatch: ' + name)
        require(compressed[:3] == b'\x1f\x8b\x08' and compressed[4:8] == b'\x00' * 4,
                'Expected gzip data with mtime=0: ' + name)
        payload = gzip.decompress(compressed)
        require(len(payload) == entry['bytes'], 'Expanded size mismatch: ' + name)
        require(digest(payload) == entry['sha256'], 'Expanded SHA256 mismatch: ' + name)
        document = json.loads(payload)
        require(isinstance(document, dict), 'Expected JSON object: ' + name)
        actual_binding = document.get('generator_table_binding', document.get('input_binding'))
        require(actual_binding == binding, 'Named-generator binding mismatch: ' + name)
        active = {}
        if 'input_files' in document:
            require(isinstance(document['input_files'], dict), 'Invalid input_files: ' + name)
            active.update(('input_files.' + key, value)
                          for key, value in document['input_files'].items())
        for field in ('input_four_sha256', 'input_seven_sha256'):
            if field in document:
                active[field] = document[field]
        declared = entry.get('input_sha256_fields', {})
        require(isinstance(declared, dict) and set(active) == set(declared),
                'Current input-hash fields differ from manifest: ' + name)
        references[name] = [(field, value, declared[field]) for field, value in active.items()]
        payloads[name] = payload
        file_hashes[name] = entry['sha256']
        compressed_bytes += len(compressed)

    checked_links = 0
    for name, refs in references.items():
        for field, actual_hash, target in refs:
            require(target in file_hashes, 'Unsupplied current input: ' + target)
            require(actual_hash == file_hashes[target],
                    'Current input SHA256 mismatch: ' + name + ' / ' + field)
            checked_links += 1

    # Check the entire destination before making the first change.
    pending, unchanged = [], []
    for name in payloads:
        target = confined_path(output_dir, name)
        if target.exists():
            require(target.is_file(), 'Destination is not a regular file: ' + str(target))
            require(digest(target.read_bytes()) == file_hashes[name],
                    'Existing file has different contents; refusing to overwrite: ' + str(target))
            unchanged.append(name)
        else:
            require(not target.is_symlink(), 'Destination is a broken symlink: ' + str(target))
            pending.append((name, target))

    for name, target in pending:
        target.parent.mkdir(parents=True, exist_ok=True)
        # Exclusive creation also refuses files created after the preflight.
        with target.open('xb') as stream:
            stream.write(payloads[name])

    result = {
        'status': 'PASS',
        'manifest_version': manifest['version'],
        'output_dir': str(output_dir),
        'archives_verified': len(entries),
        'current_input_hash_links_verified': checked_links,
        'named_generator_bindings_verified': len(entries),
        'files_restored': len(pending),
        'identical_files_kept': len(unchanged),
        'compressed_bytes': compressed_bytes,
        'expanded_bytes': sum(map(len, payloads.values())),
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--manifest', type=Path, default=DEFAULT_MANIFEST,
                        help='default: certificates/manifest.json beside this repository')
    args = parser.parse_args()
    try:
        result = restore(args.manifest, args.output_dir)
    except (OSError, ValueError, KeyError, TypeError, EOFError) as error:
        parser.exit(1, 'Certificate restore failed: ' + str(error) + '\n')
    json.dump(result, sys.stdout, ensure_ascii=False, indent=2)
    print()


if __name__ == '__main__':
    main()
