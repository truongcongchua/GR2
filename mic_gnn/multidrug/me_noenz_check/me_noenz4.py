import sys
sys.argv=[sys.argv[0]]
exec(open('me_noenz.py').read().split("sel = sys.argv")[0])
import numpy as np
for name in ['e1_disc', 'T1_base']:
    rows = load(name, RUNS[name])
    tr = collections.defaultdict(lambda: [0, 0]); seen = set()
    for fold, seed, s, d, sp, mu in rows:
        if sp == 'train' and (fold, s, d) not in seen and labels.get((s, d)) in ('S', 'R'):
            seen.add((fold, s, d)); e = enzyme(s)
            for k in ((fold, d, st.get(s), 'all'), (fold, d, st.get(s), 'noenz' if not e else 'enz')):
                tr[k][0] += labels[(s, d)] == 'R'; tr[k][1] += 1
    sub = [r for r in rows if r[4] == 'validation' and labels.get((r[2], r[3])) in ('S','R') and not enzyme(r[2]) and grp(r[2]) == 'other']
    grpz = collections.defaultdict(list); sts = collections.Counter(); stS = collections.Counter()
    for fold, seed, s, d, sp, mu in sub:
        t = labels[(s, d)]; p = str(sir.predicted_class(mu, d, bp))
        a = tr[(fold, d, st.get(s), 'all')]; n = tr[(fold, d, st.get(s), 'noenz')]; e = tr[(fold, d, st.get(s), 'enz')]
        k = 'R' if t == 'R' else ('ME' if p == 'R' else 'okS')
        grpz[k].append((a[0]/a[1] if a[1] else np.nan, n[0]/n[1] if n[1] else np.nan, e[1]/(a[1]) if a[1] else np.nan, a[1] > 0, n[1]))
        if t == 'S': stS[st.get(s)] += 1; sts[st.get(s)] += k == 'ME'
    print(f'\n== {name}: mean over pairs   [ME-S | correct-S | R]')
    for i, lab in enumerate(['ST train R% (all isolates)', 'ST train R% (no-enzyme isolates only)', 'ST share with enzyme in train', 'ST seen in train', 'n no-enz train isolates of ST']):
        print(f'{lab:40s}', ' | '.join(f'{np.nanmean([x[i] for x in grpz[g]]):.2f}' for g in ['ME', 'okS', 'R']))
    print('top STs of S pairs (ME/n):', [(k, sts[k], stS[k]) for k, _ in stS.most_common(12)])
    print('n', {g: len(v) for g, v in grpz.items()})
