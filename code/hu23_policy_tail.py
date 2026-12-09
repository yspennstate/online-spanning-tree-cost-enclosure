"""Complete the integer prefix with the same reciprocal-size policy and units."""
from pathlib import Path
from sys import argv
from hu23_policy import MASS, LENGTH, ceil_div, finish

def report(path):
    header, counts = Path(path).read_text().splitlines()
    mass,prefix,large = map(int,header.split())
    assert MASS%mass==0
    scale=MASS//mass
    cs=[int(v)*scale for v in counts.split()]
    tail=finish(cs,large*scale)
    print('prefix length upper, units of 1e-12',prefix)
    print('completion length upper, units of 1e-12',tail)
    print('certified cost upper, units of 1e-8',ceil_div((prefix+tail)**2*10**8,LENGTH**2))

if __name__=='__main__':
    report(argv[1])
