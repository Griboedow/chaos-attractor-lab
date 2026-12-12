"""Check the legacy portrait audit, or update its Markdown table with --write."""
import argparse
import json
import re
from collections import Counter
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / 'docs/attraction-audit.md'
MARKER = '<!-- audit-table -->'
NEW = {'atlas-graph', 'atlas-lace', 'atlas-solenoid',
       'frontier-shells', 'frontier-linked', 'frontier-cables',
       'frontier-rotor', 'frontier-volume', 'frontier-combs'}
EXTRA = {'ikeda-memory', 'sinkhorn-route', 'sinkhorn-choreography',
         'motor-symmetry-passages', 'cubic-material-lines'}
ATTRACTION = {'proved', 'trapped', 'open', 'excluded', 'comparison'}
CHAOS = {'proved', 'entropy', 'separate', 'regular', 'open'}


def require(condition, label):
    if not condition:
        raise ValueError(f'Invalid audit entry: {label}')


def read(name):
    return json.loads((ROOT / 'records' / name).read_text(encoding='utf-8'))


def hypotheses():
    """Check both printed decimals and their binary64 interpretations."""
    params = {name: eq['parameters'] for name, eq in
              read('portrait-equations.json')['equations'].items()}
    num = r'([0-9]+(?:\.[0-9]+)?(?:e[+-]?[0-9]+)?)'
    for name in ('motor-pair', 'motor-three', 'motor-three-asymmetric',
                 'motor-four', 'motor-five', 'motor-eight'):
        pairs = re.findall(r'ρ = ' + num + r'(?: and |, )r = ' + num, params[name])
        pairs += re.findall(r'\(ρ, r, b\) = \(' + num + ', ' + num, params[name])
        require(len(pairs) == (2 if name == 'motor-eight' else 1), name)
        for rho, r in pairs:
            require(min(Fraction(r), Fraction(float(r))) >
                    1 + max(Fraction(rho), Fraction(float(rho))) > 1, name)
    for name in ('adamax', 'adabelief'):
        matches = re.findall(r'\(' + ', '.join([num] * (3 if name == 'adamax' else 4))
                             + r'\)', params[name])
        require(len(matches) == (2 if name == 'adamax' else 1), name)
        for seq in matches:
            bounds = [sorted([Fraction(x), Fraction(float(x))]) for x in seq]
            (bl, b), (cl, c), (el, e) = bounds[:3]
            require(0 < bl <= b < 1 and 0 < cl <= c < 1 and el > 0, name)
            half = (1 - b) / (2 * (1 + b))
            if name == 'adamax':
                require(half > e, name)
            else:
                dl, d = bounds[3]
                require(0 < dl <= d < half and (half - d)**2 > e / (1 - c), name)


def link(path, n):
    base, _, anchor = path.partition('#')
    file = (ROOT / base).resolve()
    require(file.is_relative_to(ROOT) and file.is_file(), path)
    if anchor:
        text = file.read_text(encoding='utf-8')
        require(any(heading.strip().lower().replace(' ', '-') == anchor
                    for heading in re.findall(r'^#{2,6} (.+)$', text, re.M)), path)
    dest = '#' + anchor if file == DOC else '../' + path
    return f'[{n}]({dest})'


def render():
    audit = read('attraction-audit.json')
    rows = audit['rows']
    catalog = {row['id']: row for row in read('portrait-catalog.json')['rows']
               if row['id'] not in NEW}
    ids = {row['id'] for row in rows}
    require(audit['schema'] == 1 and len(catalog) == 64, 'scope')
    require(len(rows) == len(ids) and ids == catalog.keys() | EXTRA, 'IDs')
    groups = {}
    stats = Counter()
    for row in rows:
        key = row['id']
        labels = [label for case in row['cases'] for label in case['panels']]
        require(len(labels) == len(set(labels)) and all(labels), key)
        if key in catalog:
            require(labels == [p['label'] for p in catalog[key]['panels']], key)
            require(row['title'] == catalog[key]['title'], key)
        else:
            require(row['images'], key)
        for path in row.get('images', []):
            require((ROOT / path).is_file(), path)
        group = catalog.get(key, {}).get('group', 'Additional studies')
        table = groups.setdefault(group, [])
        for i, case in enumerate(row['cases']):
            a, c = case['attraction'], case['chaos']
            require(a in ATTRACTION and c in CHAOS, key)
            stats[a] += 1
            require(case['result'] and case['gap'] and case['panels'] and case['evidence'], key)
            refs = ' '.join(link(path, n) for n, path in enumerate(case['evidence'], 1))
            title = f'<a name="{key}"></a>**{row["title"]}** ' if not i else ''
            panel = ' · '.join('Case ' + s if s.isdigit() else s for s in case['panels'])
            verdict = case.get('attractionLabel', a.capitalize())
            dynamics = case.get('chaosLabel', c.capitalize())
            cols = [title + panel, f'{verdict} · {dynamics}',
                    case['result'] + ' ' + refs, case['gap']]
            require(all('|' not in s and '\n' not in s for s in cols), key)
            table.append('| ' + ' | '.join(cols) + ' |')
    print(f'{len(rows)} studies, {sum(stats.values())} case groups: {dict(stats)}')
    summary = (f"Across {sum(stats.values())} groups, **{stats['proved']}** identify a particular attracting object "
               f"(including one almost-everywhere result), **{stats['trapped']}** prove attraction to a set "
               f"whose relationship to the sampled orbit remains incomplete, **{stats['open']}** leave local "
               f"attraction open, **{stats['excluded']}** exclude it and **{stats['comparison']}** are comparisons.")
    out = ['', summary, '', ' · '.join(f'[{name}](#{name.lower().replace(" ", "-")})'
                          for name in groups)]
    for name, table in groups.items():
        out += ['', '### ' + name, '', '| Study and panel | Attraction · Dynamics | Result and evidence | Scope |',
                '| --- | --- | --- | --- |', *table, '', '[Back to case index](#case-index)']
    return '\n'.join(out) + '\n'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='regenerate the table')
    args = parser.parse_args()
    hypotheses()
    existing = DOC.read_text(encoding='utf-8')
    require(existing.count(MARKER) == 1, 'table marker')
    updated = existing.split(MARKER)[0] + MARKER + '\n' + render()
    if args.write:
        DOC.write_text(updated, encoding='utf-8')
    else:
        require(existing == updated, 'run python tools/attraction_audit.py --write')
