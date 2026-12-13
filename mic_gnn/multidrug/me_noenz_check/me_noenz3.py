import sys
sys.argv=[sys.argv[0]]
exec(open('me_noenz.py').read().split("sel = sys.argv")[0])
from sklearn.metrics import roc_auc_score
import numpy as np
K = M/'runs/kaggle_idea10_r3/idea10_r3'; C = M/'runs/cpu_idea10_e'
cfg = [('r3 T1_real (no drop)', K/'T1_real'), ('r3 node1', K/'T1_real_node1'), ('r3 d3_node (.2)', K/'T1_real_d3_node'), ('r3 node3', K/'T1_real_node3'),
       ('r3 d1_lin', K/'T1_real_d1_lin'),
       ('cpu node_int (+.5)', C/'T1_real_node_int'), ('cpu e1_nodrop', C/'T1_real_e1_nodrop'), ('cpu e1_disc', C/'T1_real_e1_disc')]
print(f"{'config':22s} | noenz-other S: ME | noenz-other R: VME | AUC | noenz-ST258 S ME | enz S ME | enz R VME")
for name, root in cfg:
    RUNS[name] = root
    if 'node_int' in name: SHIFT[name] = .5
    R = [r for r in load(name, root) if r[4] == 'validation' and labels.get((r[2], r[3])) in ('S','R')]
    g = collections.defaultdict(lambda: [0, 0])
    for r in R:
        t = labels[(r[2], r[3])]; p = str(sir.predicted_class(r[5], r[3], bp))
        k = (t, enzyme(r[2]), grp(r[2]) if not enzyme(r[2]) else '-')
        g[k][0] += 1; g[k][1] += (t == 'S' and p == 'R') or (t == 'R' and p == 'S')
    sub = [r for r in R if not enzyme(r[2]) and grp(r[2]) == 'other']
    auc = np.mean([roc_auc_score([labels[(r[2], r[3])] == 'R' for r in sub if r[3] == d], [r[5] for r in sub if r[3] == d]) for d in BETA])
    f = lambda k: f"{100*g[k][1]/max(g[k][0],1):5.1f}"
    print(f"{name:22s} | {f(('S',False,'other'))} | {f(('R',False,'other'))} | {auc:.3f} | {f(('S',False,'ST258'))} | {f(('S',True,'-'))} | {f(('R',True,'-'))}")
