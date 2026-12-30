"""Rewrite the hardcoded absolute paths across this bundle's scripts/ tree.

The analysis was originally developed under /home/claude/triage/,
/home/claude/adipose/, /home/claude/rs/, /home/claude/cisbg/report/, and
/home/claude/annoj. Most scripts carry those as top-level constants, but
several embed them inline, so editing constants alone is not enough. This
utility walks the entire scripts/ tree and rewrites every occurrence.

Usage:
    python scripts/composition/configure_paths.py \
        --root /data/ap1s2 --adipose /data/ap1s2/adipose
    python scripts/composition/configure_paths.py \
        --root /data/ap1s2 --adipose /data/ap1s2/adipose --check

--check reports what would change and writes nothing. Without it, each modified
file is backed up alongside as <name>.py.orig before being rewritten.

After running this, no absolute path from a development machine should remain
anywhere in scripts/ -- neither /home/claude/ nor the /working_dir/ paths that
some figure scripts were originally written against. The script verifies that
itself and exits non-zero if any survives.
"""
import argparse
import os
import re
import shutil
import sys

OLD_ROOT = '/home/claude/triage/'
OLD_ADIPOSE = '/home/claude/adipose/'
OLD_STATEMENT = '/home/claude/rs/'
OLD_CISBG = '/home/claude/cisbg/report/'
OLD_ANNOJ = '/home/claude/annoj'


def norm(p):
    return p.rstrip('/') + '/'


def norm_no_slash(p):
    return p.rstrip('/')


# ---- positive controls on the rewriter, with a known answer and a zero case ----
def _rewrite(text, root, adipose, statement=None, cisbg=None, annoj=None):
    statement = statement or (root + 'report/statement/')
    cisbg = cisbg or (root + 'data/cis_regulatory/background/')
    annoj = norm_no_slash(annoj) if annoj else (root.rstrip('/') + '/scripts/methylation')
    return (text.replace(OLD_ADIPOSE, adipose)
                .replace(OLD_STATEMENT, statement)
                .replace(OLD_CISBG, cisbg)
                .replace(OLD_ANNOJ, annoj)
                .replace(OLD_ROOT, root))


_s = (
    "B='/home/claude/triage/'\n"
    "P='/home/claude/triage/data/x.h5ad'\n"
    "D='/home/claude/adipose/'\n"
    "S='/home/claude/rs/f.png'\n"
    "C='/home/claude/cisbg/report/genes_X.json'\n"
    "sys.path.insert(0, '/home/claude/annoj')\n"
)
_got = _rewrite(_s, '/r/', '/a/', '/s/', '/c/', '/m')
assert _got == (
    "B='/r/'\n"
    "P='/r/data/x.h5ad'\n"
    "D='/a/'\n"
    "S='/s/f.png'\n"
    "C='/c/genes_X.json'\n"
    "sys.path.insert(0, '/m')\n"
), 'planted rewrite'
assert _rewrite('no paths here', '/r/', '/a/') == 'no paths here', 'planted zero case'
assert '/home/claude/' not in _got, 'planted completeness'
assert _rewrite('/home/claude/adipose/x', '/r/', '/a/') == '/a/x', 'planted precedence'
assert _rewrite('/home/claude/cisbg/report/x.csv', '/r/', '/a/') == '/r/data/cis_regulatory/background/x.csv', 'planted cisbg default'
assert _rewrite('/home/claude/annoj', '/r/', '/a/') == '/r/scripts/methylation', 'planted annoj default'


def iter_python_scripts(scripts_root):
    """Yield sorted (relpath, abspath) for all .py files under scripts_root excluding configure_paths.py."""
    found = []
    for dirpath, dirnames, filenames in os.walk(scripts_root):
        dirnames.sort()
        for fn in sorted(filenames):
            if fn.endswith('.py') and fn != 'configure_paths.py':
                absp = os.path.join(dirpath, fn)
                relp = os.path.relpath(absp, scripts_root)
                found.append((relp, absp))
    return sorted(found)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', required=True,
                    help='repository root holding data/, scripts/, report/')
    ap.add_argument('--adipose', required=True,
                    help='directory holding the four adipose .h5ad files')
    ap.add_argument('--statement-out', default=None,
                    help='where make_statement_figures.py writes '
                         '(default <root>/report/statement/)')
    ap.add_argument('--cisbg-out', default=None,
                    help='directory for cis-regulatory background outputs '
                         '(default <root>/data/cis_regulatory/background/)')
    ap.add_argument('--annoj', default=None,
                    help='directory containing annoj helper modules for methylation scripts '
                         '(default <root>/scripts/methylation)')
    ap.add_argument('--check', action='store_true', help='report only, write nothing')
    a = ap.parse_args()

    root, adipose = norm(a.root), norm(a.adipose)
    statement = norm(a.statement_out) if a.statement_out else root + 'report/statement/'
    cisbg = norm(a.cisbg_out) if a.cisbg_out else root + 'data/cis_regulatory/background/'
    annoj = norm_no_slash(a.annoj) if a.annoj else (root.rstrip('/') + '/scripts/methylation')
    if not a.check:
        os.makedirs(statement, exist_ok=True)
        os.makedirs(cisbg, exist_ok=True)

    # Walk the entire scripts/ directory (parent of scripts/composition/)
    here = os.path.dirname(os.path.abspath(__file__))
    scripts_root = os.path.dirname(here) if os.path.basename(here) == 'composition' else here
    files = iter_python_scripts(scripts_root)

    touched, total = [], 0
    for relp, absp in files:
        src = open(absp).read()
        n = (src.count(OLD_ROOT) + src.count(OLD_ADIPOSE) + src.count(OLD_STATEMENT)
             + src.count(OLD_CISBG) + src.count(OLD_ANNOJ))
        if not n:
            continue
        total += n
        touched.append((relp, n))
        if not a.check:
            shutil.copyfile(absp, absp + '.orig')
            open(absp, 'w').write(_rewrite(src, root, adipose, statement, cisbg, annoj))

    for relp, n in touched:
        print('%-45s %3d occurrence(s)' % (relp, n))
    print('\n%d file(s), %d occurrence(s)%s'
          % (len(touched), total, ' (check only, nothing written)' if a.check else ''))

    if a.check:
        return 0

    # Completeness: no absolute path from a development machine may survive
    # anywhere in scripts/. Checking only /home/claude/ would pass a file whose
    # paths point at /working_dir/, so both prefixes are scanned.
    left = []
    for relp, absp in files:
        src = open(absp).read()
        for pat in (r'/home/claude/[A-Za-z0-9_./-]*',
                    r'/working_dir/[A-Za-z0-9_./=-]*'):
            for m in re.finditer(pat, src):
                left.append((relp, m.group(0)))
    if left:
        print('\nFAIL: paths still pointing at the original machine:')
        for relp, s in left:
            print('  %-43s %s' % (relp, s))
        return 1
    print('no development-machine paths remain across scripts/')
    return 0


if __name__ == '__main__':
    sys.exit(main())
