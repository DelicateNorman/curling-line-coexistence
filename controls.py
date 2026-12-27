"""Exact margins and checks against broken certificates."""

import json
from copy import deepcopy
from verify import field, avg, poisson, x, y, z, Q

assert (1 + Q(224, 100)) ** 2 < Q(75, 1000) * 144
assert Q(224, 100) ** 2 > 5
assert Q(59, 68) < Q(932, 1000) ** 2
gap = Q(47, 100) * Q(155, 100) - Q(53, 100)
assert gap >= Q(1985, 10000) > Q(36, 100) * Q(53, 100)
assert (Q(994, 1000) - Q(3, 10)) ** 2 > Q(53, 100) * (Q(5, 6) + Q(11, 100) ** 2 / gap)
assert Q(932, 1000) ** 2 + Q(6, 1000) ** 2 + Q(12, 100) + Q(1, 100) ** 2 < 1
assert (2 * Q(3, 10) * Q(6, 1000)) ** 2 > 5 * Q(16, 10000) ** 2
print("separation, transverse circulation and threshold margins: OK")
for g, n in [
    (x, 1),
    (x * y, 2),
    (x**3 - 3 * x * y**2, 3),
    (35 * z**4 - 30 * z**2 + 3, 4),
]:
    assert avg((poisson(g) - g / (n + 1)) ** 2, True) == 0
print("four exterior harmonics: OK")
with open("field.json") as file:
    rows = json.load(file)


def reject(name, change):
    data = deepcopy(rows)
    change(data)
    try:
        field(data)
    except AssertionError:
        print(name, "rejected")
    else:
        raise RuntimeError(name)


reject("charged extension", lambda r: r[0].append([1, 0, 0, "1/1000"]))
reject("repeated monomial", lambda r: r[1].append(r[1][0]))
reject("wrong degree", lambda r: r[2].append([9, 0, 0, "1/2"]))
reject("missing component", lambda r: r.pop())
reject("wrong norm", lambda r: r[0][0].__setitem__(3, "100"))

def r(s):
    return Q(int(s.replace(".","")),10**len(s.split(".")[1]))

q=r(".03")
assert (Q(6,5)*r(".994")**2-1)*r(".08")>Q(6,5)*r(".11")**2
assert (1-q)*r("1.55")-q-r(".08")>r("1.39")
assert r(".708")**2>Q(1,2)
assert r(".15")**2>q*(r(".708")+r(".15"))**2
assert 1+4*r(".86")**2<4
assert q/(2*(1-q)*r("1.39"))<r(".0112")<r(".106")**2
assert 1/(2*(1-q))<r(".516")
assert q/r("1.39")*r("1.106")**2<r(".027")
assert (1+r("1.027")+r(".516")+r(".0112"))*r(".39")<1
assert r(".645")*(1+(1-r(".15")**2)**2)-1>r(".26")
assert r(".26")*r(".39")/9>r(".0112")
print("strengthened threshold constants: OK")
