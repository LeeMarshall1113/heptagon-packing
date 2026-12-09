import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xF00)
"""Test: the stuck-box count survives checkpoint/dump resumes (referee 2026-12-08, weak point 4).

A tiny main-mode problem is made to produce stuck boxes on purpose: the target is unreachable
(1e9) and minw = 0.025 on a box of width 0.04, so every feasible leaf after one split per
coordinate is stuck. The uninterrupted run gives the reference count S0 and stuck-box multiset.
Then:
  (1) dump after one batch, resume          -> cumulative stuck == S0, resumes == 1
  (2) two dumps, two resumes (a chain)       -> cumulative stuck == S0, resumes == 2
  (3) resume from the last HEPT_CKPT file    -> cumulative stuck == S0
  (4) HEPT_ABORT_ON_STUCK=1 stops at the first stuck box; resuming its dump -> S0
  (5) the stuck boxes saved via HEPT_STUCK equal the reference multiset in (1)-(4)
  (6) a resume file without sidecar is refused; HEPT_LEGACY_RESUME=1 accepts it and reports
      stuck_prior_known false
  (7) a sidecar that belongs to another stack file (sha mismatch) is refused
Run from the repo root:  python src/test_stuck_resume.py   (about a minute; exit 0 = pass)
"""
import os, sys, json, shutil, tempfile
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import bnb2
from rig import InvariantError

MU = [-1.1684855e-12, -1.1684853e-12]
F = bnb2.FTrans('runs/f_w030.npy', 3, 2, mu=MU)
DL = [1.9149801, 0.8896, 1.6007, 0.7941123, 0.3453134, 0.3453134]
REG = {'lo': [2.0, 0.90, 1.70] + [v - 0.02 for v in DL[3:]], 'hi': [2.04, 0.94, 1.74] + [v + 0.02 for v in DL[3:]]}
TARGET, MINW, BATCH = 1e9, 0.025, 4
ENV = ('HEPT_RESUME', 'HEPT_CKPT', 'HEPT_CKPT_EVERY', 'HEPT_ABORT_ON_STUCK', 'HEPT_RESUME_STATE', 'HEPT_LEGACY_RESUME')
TMP = tempfile.mkdtemp(prefix='stuck_test_')
fails = []

def go(tlimit=1e9, dump=None, stuckfile=None, **env):
    for k_ in ENV: os.environ.pop(k_, None)
    os.environ.update({k_: str(v) for k_, v in env.items()})
    bnb2.STUCK_DUMP = stuckfile
    return bnb2.run(F, REG, TARGET, tlimit, minw=MINW, batch=BATCH, log_every=1e9, dump=dump)

def boxes(path):
    return sorted(map(tuple, np.load(path).reshape(-1, 12).tolist())) if os.path.exists(path) else []

def check(name, cond, detail=''):
    print(('PASS ' if cond else 'FAIL ') + name + ('' if cond else '   ' + str(detail)), flush=True)
    if not cond: fails.append(name)

def T(name): return os.path.join(TMP, name)

# reference, uninterrupted
r0 = go(stuckfile=T('ref_stuck.npy')); S0 = r0['stuck']; ref = boxes(T('ref_stuck.npy'))
print('reference run:', json.dumps({q: r0[q] for q in ('processed', 'stuck', 'infeasible', 'split', 'done')}), flush=True)
check('reference run has stuck boxes (the test is meaningful)', S0 > 0 and len(ref) == S0, (S0, len(ref)))
check('reference run: stuck_this_run == stuck, prior 0', r0['stuck_this_run'] == S0 and r0['stuck_prior'] == 0 and r0['resumes'] == 0)

# (1) one dump + resume
r1 = go(tlimit=-1, dump=T('d1'))
check('(1) interrupted run is not done', not r1['done'] and os.path.exists(T('d1.npy.state.json')))
r1b = go(stuckfile=T('s1.npy'), HEPT_RESUME=T('d1.npy'))
check('(1) resumed run reports cumulative stuck == S0', r1b['stuck'] == S0, (r1b['stuck'], S0))
check('(1) prior + this run add up', r1b['stuck_prior'] + r1b['stuck_this_run'] == S0 and r1b['stuck_prior'] == r1['stuck'],
      (r1b['stuck_prior'], r1b['stuck_this_run'], r1['stuck']))
check('(1) resumes == 1, prior known', r1b['resumes'] == 1 and r1b['stuck_prior_known'] is True)
check('(1) stuck-box multiset == reference', boxes(T('s1.npy')) == ref)
# how the OLD driver would have reported it: only the post-resume part
print(f'     (old driver would have printed stuck {r1b["stuck_this_run"]} here instead of {S0})', flush=True)

# (2) chain of two resumes; pick dump points that do carry stuck boxes across
r2 = go(tlimit=-1, dump=T('d2a'))
cnt = 0; r2b = None; src = T('d2a.npy')
while True:                      # advance one batch at a time until some stuck box exists, then dump
    cnt += 1
    r2b = go(tlimit=-1, dump=T(f'd2_{cnt}'), HEPT_RESUME=src); src = T(f'd2_{cnt}.npy')
    if r2b['stuck'] > 0 or r2b['done'] or cnt > 200: break
check('(2) chain reached a dump with stuck boxes before the end', r2b['stuck'] > 0 and not r2b['done'], r2b)
r2c = go(stuckfile=T('s2.npy'), HEPT_RESUME=src)
check('(2) chained resume: cumulative stuck == S0', r2c['stuck'] == S0, (r2c['stuck'], S0))
check('(2) chained resume: resumes counts every hop', r2c['resumes'] == cnt + 1, (r2c['resumes'], cnt + 1))
check('(2) stuck-box multiset == reference', boxes(T('s2.npy')) == ref)

# (3) checkpoint written every iteration; resume from the last one (taken just before the last batch)
r3 = go(HEPT_CKPT=T('ck.npy'), HEPT_CKPT_EVERY=-1)
S_ck = json.load(open(T('ck.npy.state.json')))['stuck_total']
r3b = go(stuckfile=T('s3.npy'), HEPT_RESUME=T('ck.npy'))
check('(3) final checkpoint carried stuck boxes', S_ck > 0, S_ck)
check('(3) resume from checkpoint: cumulative stuck == S0', r3b['stuck'] == S0 and r3['stuck'] == S0, (r3b['stuck'], r3['stuck'], S0))
check('(3) stuck-box multiset == reference', boxes(T('s3.npy')) == ref)

# (4) abort on the first stuck box, then resume
r4 = go(dump=T('d4'), HEPT_ABORT_ON_STUCK=1)
check('(4) abort-on-stuck stops early', r4.get('aborted') == 'stuck' and not r4['done'] and 0 < r4['stuck'] <= S0, r4)
r4b = go(stuckfile=T('s4.npy'), HEPT_RESUME=T('d4.npy'))
check('(4) resume after abort: cumulative stuck == S0', r4b['stuck'] == S0, (r4b['stuck'], S0))
check('(4) stuck-box multiset == reference', boxes(T('s4.npy')) == ref)

# (6) legacy resume file without a sidecar
shutil.copy(T('d1.npy'), T('legacy.npy'))
try:
    go(HEPT_RESUME=T('legacy.npy')); check('(6) resume without sidecar is refused', False)
except RuntimeError:
    check('(6) resume without sidecar is refused', True)
r6 = go(HEPT_RESUME=T('legacy.npy'), HEPT_LEGACY_RESUME=1)
check('(6) legacy resume reports stuck_prior_known false', r6['stuck_prior_known'] is False and r6['stuck_prior'] is None, r6)

# (7) sidecar of a different stack file
shutil.copy(T('d1.npy'), T('tamper.npy')); shutil.copy(T('d2_1.npy.state.json'), T('tamper.npy.state.json'))
try:
    go(HEPT_RESUME=T('tamper.npy')); check('(7) mismatched sidecar is refused', False)
except InvariantError:
    check('(7) mismatched sidecar is refused', True)

for k_ in ENV: os.environ.pop(k_, None)
shutil.rmtree(TMP, ignore_errors=True)
print('ALL PASS' if not fails else f'FAILED: {fails}')
sys.exit(0 if not fails else 1)
