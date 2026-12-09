"""Rational upper certificate for a finite merger schedule and its completion.

Run with the policy TSV, the prefix duration, and the substeps per TSV row.
Sizes at or above the column count are pooled only for setting prices.
"""
from math import isqrt
from pathlib import Path
import sys

MASS = 10**18
SCORE = 10**7
ENERGY = 10**24
LENGTH = 10**12


def ceil_div(a, b):
    return (a + b - 1) // b


def sqrt_up(num, den):
    """Upper integer bound on sqrt(num/den)."""
    return isqrt(num // den) + 1


def prices(path):
    rows = [[int(s) for s in line.split()] for line in path.read_text().splitlines()]
    size = len(rows[0])
    assert all(len(row) == size for row in rows)
    return rows


def vertex_masses(count, size):
    small = [i * count[i] for i in range(1, size)]
    return [0, *small, MASS-sum(small)]


def prefix(rows, time, steps):
    size = len(rows[0])
    count = [0] * (size+1)
    count[1] = MASS
    total = 0
    large_reciprocal = 0
    for row in rows:
        pos = [0, *row]
        moves = []
        for i in range(1, size):
            for j in range(i, size+1):
                dest = min(i+j, size)
                threshold = pos[i]+pos[j]-pos[dest]
                if threshold > 0:
                    diag = 1+(i == j)
                    denom = MASS*SCORE*len(rows)*steps*diag
                    moves.append((i, j, dest, time*threshold, denom, diag))
        for _ in range(steps):
            left = vertex_masses(count, size)
            delta = [0] * (size+1)
            square_terms = []
            births = 0
            absorption = 0
            for i,j,dest,w,denom,diag in moves:
                supply = left[i]*left[j]
                units = supply*w//denom
                if units:
                    if j==size:
                        absorption += units*i*size//(size+i)
                    elif dest==size:
                        births += ceil_div(units, i+j)
                    delta[i] -= units
                    delta[j] -= units
                    delta[dest] += units
                    square_terms.append((i,j,units*units*diag*ENERGY,supply))
            count = [c+d for c,d in zip(count,delta)]
            right = vertex_masses(count, size)
            assert min(count) >= 0 and min(right) >= 0
            if absorption:
                large_reciprocal = ceil_div(large_reciprocal*right[size],
                                            right[size]+absorption)
            large_reciprocal += births
            energy = 0
            for i,j,square,supply in square_terms:
                right_supply = right[i]*right[j]
                assert right_supply > 0
                energy += ceil_div(square,supply) + ceil_div(square,right_supply)
            total += sqrt_up(energy*LENGTH**2,4*ENERGY)
    return total, count, large_reciprocal


def finish(count, large_reciprocal, grid=2048):
    size=len(count)-1
    # m=sum(count_i/i)/MASS is an upper bound including the large class.
    upper_m = sum(ceil_div(count[i],i) for i in range(1,size))
    upper_m += min(large_reciprocal,ceil_div(count[size],size))
    k=sum(count)
    a=2*upper_m*MASS-k*k
    b=3*k*k
    assert a > 0
    values=[sqrt_up((a*grid*grid+b*t*t)*LENGTH**2,(MASS*grid)**2)
            for t in range(grid+1)]
    return ceil_div(values[0]+2*sum(values[1:-1])+values[-1],2*grid)


if __name__ == '__main__':
    rows = prices(Path(sys.argv[1]))
    prefix_length, counts, large_reciprocal = prefix(rows, int(sys.argv[2]), int(sys.argv[3]))
    completion_length = finish(counts, large_reciprocal)
    total = prefix_length+completion_length
    print('prefix length upper, units of 1e-12',prefix_length)
    print('completion length upper, units of 1e-12',completion_length)
    print('certified cost upper, units of 1e-8',ceil_div(total**2*10**8,LENGTH**2))
