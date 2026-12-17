"""Walk every controls_*.json under a report directory and report pass/fail.

Usage:  python verify_controls.py <report_dir>

Exits non-zero if any control in any file failed, so it can gate a rerun.
Its own behaviour is checked first against planted structures whose answer is
known, including the zero case of a file with no controls at all.
"""
import json, os, sys

def walk(o):
    """Collect every 'pass' boolean at any depth."""
    out = []
    if isinstance(o, dict):
        if 'pass' in o:
            out.append(bool(o['pass']))
        for v in o.values():
            out += walk(v)
    elif isinstance(o, list):
        for v in o:
            out += walk(v)
    return out

# ---- positive controls on this script's own collector ----
assert walk({'a': {'pass': True}, 'b': {'pass': False}}) == [True, False], 'planted mixed'
assert walk({'a': {'b': {'c': {'pass': True}}}}) == [True], 'planted nested'
assert walk({'a': 1, 'b': 'x'}) == [], 'planted zero case: no controls found'
assert walk([{'pass': True}, {'pass': True}]) == [True, True], 'planted list'

# the filter itself, against a planted listing whose right answer is known
def _match(names):
    return [f for f in sorted(names)
            if f.endswith('.json') and (f == 'controls.json' or f.startswith('controls_'))]
assert _match(['controls.json', 'controls_a.json', 'other.json', 'controls_b.txt']) == \
       ['controls.json', 'controls_a.json'], 'planted filter'
assert _match(['nothing.json']) == [], 'planted filter zero case'

def check_manifest(d, counts, manifest_path):
    """Compare what was found against the shipped expectation.

    Without this the verifier only reports on whichever files happen to exist,
    so a control file that never got written would pass silently.
    """
    man = json.load(open(manifest_path))
    exp = man['files']
    bad = 0
    missing = sorted(set(exp) - set(counts))
    extra = sorted(set(counts) - set(exp))
    for f in missing:
        print('MISSING   %-42s expected %d checks' % (f, exp[f])); bad += 1
    for f in extra:
        print('UNEXPECTED %-41s %d checks (not in manifest)' % (f, counts[f]))
    for f in sorted(set(exp) & set(counts)):
        if counts[f] < exp[f]:
            print('SHORT     %-42s %d checks, expected %d' % (f, counts[f], exp[f])); bad += 1
    tot = sum(counts.values())
    print('\nmanifest: %d files / %d checks expected; found %d files / %d checks'
          % (man['total_files'], man['total_checks'], len(counts), tot))
    return bad


def main(d, manifest_path=None):
    # Match 'controls.json' as well as 'controls_*.json'. An earlier version of
    # this filter required the underscore and silently skipped 'controls.json',
    # which is the whole failure mode these checks exist to prevent.
    all_json = sorted(f for f in os.listdir(d) if f.endswith('.json'))
    files = [f for f in all_json if f == 'controls.json' or f.startswith('controls_')]
    skipped = [f for f in all_json if f not in files and 'control' in f.lower()]
    if skipped:
        print('WARNING: json files with "control" in the name that this filter did '
              'not match: %s' % ', '.join(skipped))
    if not files:
        print('NO control files found in %s' % d)
        return 1
    bad = 0
    counts = {}
    for f in files:
        try:
            p = walk(json.load(open(os.path.join(d, f))))
        except Exception as e:
            print('%-44s UNREADABLE: %s' % (f, e)); bad += 1; continue
        if not p:
            print('%-44s no pass flags found' % f); bad += 1; continue
        counts[f] = len(p)
        ok = all(p)
        print('%-44s %3d checks  %s' % (f, len(p), 'PASS' if ok else 'FAIL'))
        if not ok:
            bad += 1
    print('\n%d file(s) with a problem out of %d' % (bad, len(files)))
    if manifest_path and os.path.exists(manifest_path):
        print()
        bad += check_manifest(d, counts, manifest_path)
    elif manifest_path:
        print('\nNOTE: manifest %s not found; only the files present were checked, '
              'so a control file that was never written would not be noticed.'
              % manifest_path)
    return 1 if bad else 0

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    d = args[0] if args else 'report'
    # --expect <path> enforces the shipped manifest; default looks for it beside
    # the bundle root. Pass --no-expect to check only what is present.
    man = None
    if '--no-expect' not in sys.argv:
        here = os.path.dirname(os.path.abspath(__file__))
        for cand in (next((a.split('=', 1)[1] for a in sys.argv if a.startswith('--expect=')), None),
                     # merged deposit layout: scripts/composition/ -> data/composition/
                     os.path.join(here, '..', '..', 'data', 'composition',
                                  'expected_controls.json'),
                     # original handover layout: scripts/ -> bundle root
                     os.path.join(here, '..', 'expected_controls.json')):
            if cand and (cand == next((a.split('=', 1)[1] for a in sys.argv
                                       if a.startswith('--expect=')), None)
                         or os.path.exists(cand)):
                man = cand
                break
    sys.exit(main(d, man))
