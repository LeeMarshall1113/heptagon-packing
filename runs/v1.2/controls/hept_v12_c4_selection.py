"""C4: the old ball-selection max is not an upper bound; the v1.2 exact-endpoint max is."""
from flint import arb, ctx
ctx.prec = 200
a = arb(1, 1e-6); b = arb(1, 1e-3)
old = max(abs(x) for x in [a, b])
old_key = max([a, b], key=lambda x: float(abs(x).upper()))
new = max(abs(x).upper() for x in [a, b])
bound = arb('1.0005')
print('old max (ball compare):', old.str(10, radius=True), ' upper', old.upper().str(10))
print('old check old<1.0005:', bool(old < bound), '(passes = unsound: b reaches', b.upper().str(10), ')')
print('float-key variant upper:', old_key.upper().str(10))
print('new max (exact uppers):', new.str(10), ' check new<1.0005:', bool(new < bound))
ok = bool(old < bound) and not bool(new < bound)
print('C4', 'PASS (old rule accepts, new rule rejects)' if ok else 'UNEXPECTED')
