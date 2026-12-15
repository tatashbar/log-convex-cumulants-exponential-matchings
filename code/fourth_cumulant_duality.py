import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
a=json.loads(Path("fourth_cumulant_words.out").read_text())[-1]["answer"]
b=json.loads(Path("fourth_cumulant_enclosure.out").read_text())["terms"]
def word(index):
    return "".join("0"*(v-1)+"1" for v in index)
def dual(w):
    return w[::-1].translate(str.maketrans("01","10"))
def key(w):
    return min(w,dual(w))
lhs=defaultdict(Fraction)
rhs=defaultdict(Fraction)
for w,c in a.items():
    lhs[key(w)]+=Fraction(c)
for ind,c in b:
    rhs[key(word(ind))]+=Fraction(c)
assert {w:c for w,c in lhs.items() if c} == dict(rhs)
print("Exact HPL-to-enclosure coefficient match under duality.")

