"""Verify every submitted release file, not just the hashes that happen to match."""
from pathlib import Path
import argparse
import hashlib
import re
import sys

SKIP={'SHA256SUMS'}
IGNORE={'.coverage'}

def verify(root):
    root=Path(root).resolve()
    manifest=root/'SHA256SUMS'
    if not manifest.is_file():raise ValueError('missing SHA256SUMS')
    expected={}
    for line in manifest.read_text(encoding='utf-8').splitlines():
        match=re.fullmatch(r'([a-f0-9]{64})  ([^\r\n]+)',line)
        if not match:raise ValueError('malformed manifest')
        digest,relative=match.groups()
        if relative in expected:raise ValueError('duplicate manifest item')
        file=(root/relative).resolve()
        if root not in file.parents:raise ValueError('out-of-tree file')
        expected[relative]=digest
    actual={p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in root.rglob('*')
           if p.is_file() and not any(k in p.parts for k in ('__pycache__','.pytest_cache','build','dist')) and
           p.name not in SKIP|IGNORE and not p.name.endswith('.pyc') and '.egg-info' not in str(p)}
    missing=sorted(set(expected)-set(actual));extra=sorted(set(actual)-set(expected))
    changed=sorted(k for k in set(expected)&set(actual) if expected[k]!=actual[k])
    return {'expected_files':len(expected),'matched':len(expected)-len(missing)-len(changed),
        'missing':missing,'extra':extra,'mismatched':changed,'pass':not (missing or extra or changed)}

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('root',nargs='?',default=str(Path(__file__).resolve().parents[1]))
    args=parser.parse_args()
    result=verify(args.root)
    print(result)
    sys.exit(0 if result['pass'] else 1)
