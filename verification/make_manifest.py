"""
make_manifest.py  -  freeze record of the framework (activities B1, B7)

    python make_manifest.py [run_folder ...]

Writes manifest_<date>.txt in the verification folder: SHA-256 of every script, the wear
subroutine, the amplitudes, the geometry and mesh files, and (if run folders are given) of
the input file and wear_params.txt actually used. Two runs used the same model if and only
if their hashes are equal. Add the Abaqus version by hand, or run it as "abq2024 python".
"""
import os, sys, hashlib, time, platform
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
def sha(fn):
    h = hashlib.sha256()
    with open(fn, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()
files = []
for d, pat in ((ROOT, ('.py', '.for', '.inp')), (os.path.join(ROOT, 'geometry'), ('.json', '.step')), (os.path.join(ROOT, 'mesh'), ('.inp',)), (HERE, ('.py', '.f90'))):
    if os.path.isdir(d):
        files += [os.path.join(d, f) for f in sorted(os.listdir(d)) if f.endswith(pat)]
for r in sys.argv[1:]:
    r = os.path.abspath(r)
    files += [os.path.join(r, f) for f in sorted(os.listdir(r)) if f.endswith(('.inp', '.for')) or f == 'wear_params.txt']
out = ['Framework manifest, %s' % time.strftime('%Y-%m-%d %H:%M'), 'computer: %s, python %s' % (platform.node(), platform.python_version())]
try:
    import abaqus  # noqa
    out.append('run under Abaqus Python')
except Exception:
    out.append('Abaqus version: (fill in, for example "Abaqus 2024, build ...", from "abq2024 information=release")')
out.append('Fortran compiler: (fill in, from "ifort /logo")'); out.append('')
for f in files:
    out.append('%s  %10d  %s' % (sha(f), os.path.getsize(f), os.path.relpath(f, ROOT)))
fn = os.path.join(HERE, 'manifest_%s.txt' % time.strftime('%Y%m%d'))
open(fn, 'w').write('\n'.join(out)+'\n'); print('\n'.join(out)); print('\nwritten ' + fn)
