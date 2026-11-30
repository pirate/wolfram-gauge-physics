#!/usr/bin/env python3
"""Uniform full-image D_p connections at Q=F, without burn-in.

One reflection face solves the surface constraint. Sampling changes only
the initial ensemble, never the local dynamics. All discrete draws use
integer counts; p must be an odd prime.
"""
import math
import random

import numpy as np

from fiber_refinement_limit import geometry, kind, read
from fiber_finite_reference import multiply, inverse


class PrimeStationary:
    def __init__(self, side, p):
        assert p >= 3 and all(p%d for d in range(2,math.isqrt(p)+1))
        self.side, self.p, self.F = side,p,2*side*side
        self.oracle, self.args = geometry(side)
        self.ids = {edge:i for i,edge in enumerate(self.oracle.edges)}
        self.order = [2*(y*side+x)+i for y in reversed(range(side)) for x in range(side) for i in (1,0)]
        F = self.F
        self.weights = [p**F-1]+[math.comb(F,k)*math.comb(F-k,k)*p**(F-2*k)*(p-1)**k for k in range(1,F//2)]

    def product(self, elements):
        value = 0
        for h in elements:
            value = multiply(value,int(h),self.p)
        return value

    def reconstruct(self,A,B,h):
        L,p = self.side,self.p
        squares = [[multiply(h[2*(y*L+x)+1],h[2*(y*L+x)],p) for x in range(L)] for y in range(L)]
        vertical,wraps = [],[A]
        for y in range(L):
            row = [B if y == L-1 else 0]
            for x in range(L-1):
                row.append(multiply(row[-1],squares[y][x],p))
            vertical.append(row)
            row_product = self.product(squares[y])
            if y < L-1:
                wraps.append(multiply(wraps[-1],inverse(row_product,p),p))
            else:
                assert self.product([B,wraps[-1],inverse(row_product,p),inverse(B,p)]) == A
        raw = [0]*len(self.oracle.edges)
        def put(x,y,dx,dy,value):
            u,v = (y%L)*L+x%L,((y+dy)%L)*L+(x+dx)%L
            raw[self.ids[tuple(sorted((u,v)))]] = value if u<v else inverse(value,p)
        for y in range(L):
            for x in range(L):
                horizontal = wraps[y] if x == L-1 else 0
                put(x,y,1,0,horizontal)
                put(x,y,0,1,vertical[y][x])
                put(x,y,1,1,self.product([vertical[y][(x+1)%L],horizontal,inverse(h[2*(y*L+x)],p)]))
        return raw

    def sample(self,rng,fixed_k=None):
        p,F = self.p,self.F
        if fixed_k is None:
            draw = rng.randrange(sum(self.weights))
            for k,w in enumerate(self.weights):
                if draw < w:
                    break
                draw -= w
        else:
            k = fixed_k
        assert 0 <= k < F//2
        q = [0]*k+[2]*k+[1]*(F-2*k)
        rng.shuffle(q)
        solve_index = next(i for i,f in enumerate(self.order) if q[f] == 1)
        for attempt in range(10000):
            A,B = rng.randrange(2*p),rng.randrange(2*p)
            h = [0 if v == 0 else rng.randrange(p,2*p) if v == 1 else rng.randrange(1,p) for v in q]
            target = self.product([inverse(B,p),inverse(A,p),B,A])
            left = self.product(h[f] for f in self.order[:solve_index])
            right = self.product(h[f] for f in self.order[solve_index+1:])
            h[self.order[solve_index]] = self.product([inverse(left,p),target,inverse(right,p)])
            assert h[self.order[solve_index]] >= p
            # At k=0 the only proper subgroup containing reflections is C2.
            if k == 0:
                r = h[0]
                if all(x in (0,r) for x in (A,B,*h)):
                    continue
            assert self.product(h[f] for f in self.order) == target
            raw = self.reconstruct(A,B,h)
            frames = [0]+[rng.randrange(2*p) for _ in range(self.side*self.side-1)]
            raw = np.array([self.product([frames[v],a,inverse(frames[u],p)])
                            for (u,v),a in zip(self.oracle.edges,raw)],dtype=np.int64)
            fe,fr = self.args[2:4]
            actual = [kind(read(raw,fe[f],fr[f],p),p) for f in range(F)]
            assert actual == q
            return raw,k,attempt+1
        raise RuntimeError('Full-image conditioning exhausted; no sample returned')


if __name__ == '__main__':
    for side,p in ((4,3),(4,257),(8,4099),(16,65537)):
        sampler = PrimeStationary(side,p)
        draws = [sampler.sample(random.Random(93001+i))[1:] for i in range(32)]
        print({'side':side,'p':p,'draws':draws},flush=True)
