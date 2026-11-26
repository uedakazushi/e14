#!/usr/bin/env python3
"""Finite weight checks for the big principal loci and canonical characters.
This checks combinatorics used in a proof; it does not prove the GIT inputs.
"""
from fractions import Fraction as F
from collections import Counter

def weights(r,s):
 return [(1-i)*r+(i-4)*s for i in range(6)]+[(2-j)*r+(j-6)*s for j in range(9)]+[r,s]
critical={F(0),F(1),F(-1)}
for i in range(6):
 if i!=4 and F(i-1,i-4)<=1: critical.add(F(i-1,i-4))
for j in range(9):
 if j!=6 and F(j-2,j-6)<=1: critical.add(F(j-2,j-6))
critical=sorted(critical)
samples=set(critical)
samples.add(critical[0]-1)
samples.update((a+b)/2 for a,b in zip(critical,critical[1:]))
rows=[]
for s in sorted(samples):
 vals=weights(1,s)
 wdim=sum(x>=0 for x in vals)
 z_upper=wdim+(1+s>=0)
 assert wdim<= (11 if s<0 else 7)
 assert z_upper<= (12 if s<0 else 8)
 rows.append((str(s),wdim,z_upper))
assert sum(x>=0 for x in weights(0,-1))==13
# Here c has negative weight, and g vanishes automatically on the nonnegative subspace.
finite={}
for m in range(2,8):
 ac=[i for i in range(6) if (i-4)%m==0]
 bc=[j for j in range(9) if (j-6)%m==0]
 wdim=len(ac)+len(bc)+1
 zdim=wdim-(8 in bc) # on u != 0, c=v=0 gives b8=0
 finite[m]={'a_indices':ac,'b_indices':bc,'W_fixed_dimension':wdim,'Z_fixed_dimension':zdim}
assert [finite[m]['W_fixed_dimension'] for m in range(2,7)]==[9,6,5,4,4]
assert [finite[m]['Z_fixed_dimension'] for m in range(2,7)]==[8,6,5,4,4]
assert finite[7]['W_fixed_dimension']==3
assert 6*(-3)+9*(-4)+2 == -52
assert 6*4+9*6==78
assert -52+2-4 == -54
assert 78+3-6==75
assert (52//2,54//2)==(26,27)
print({'positive_r_chamber_samples':rows,'finite_fixed_spaces':finite,
       'canonical_even':{'k_shift':78,'lambda_character':-52},
       'canonical_full':{'k_shift':75,'lambda_character':-54},
       'N_shift':156,'det_cover_shift':12,'status':'PASS'})
