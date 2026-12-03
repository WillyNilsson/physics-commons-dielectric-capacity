"""Exact and independent numerical checks for the finite dielectric capacity-gap theorem."""
import cmath
import itertools
import math
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache


def layer_gain(k, contrast, match):
    y = match**2 / contrast**(2*k)
    return 4*y/(1+y)**2


@lru_cache(maxsize=None)
def power_product(sorted_gains, snr):
    """Exact 2**capacity from the positive-power KKT equations."""
    inv = [1/x for x in sorted_gains]
    for count in range(1, len(inv)+1):
        level = (snr+sum(inv[:count]))/count
        if count == len(inv) or level <= inv[count]:
            return math.prod(level*g for g in sorted_gains[:count])
    raise AssertionError("no water level")


def optimum_product(pixels, editable_pixels, snr, low, high):
    """The two-gain closed form, separate from generic water filling."""
    m = editable_pixels
    if m == 0 or high <= low:
        return (1+snr*low/pixels)**pixels
    if m == pixels or snr <= m*(1/low-1/high):
        return (1+snr*high/m)**m
    level = (snr+m/high+(pixels-m)/low)/pixels
    return level**pixels * high**m * low**(pixels-m)


def interface_gain(indices, p, match, epsilon=0., subdivisions=1):
    """Independent reflection recursion with the exact uniform-cell propagator."""
    layers = [float(n) for n in indices for _ in range(subdivisions)]
    right = float(match**2)
    reflected = 0j
    for n in reversed(layers):
        interface = (n-right)/(n+right)
        reflected = (interface+reflected)/(1+interface*reflected)
        reflected *= cmath.exp(1j*math.pi*p*n*(1+epsilon)/subdivisions)
        right = n
    interface = (1-right)/(1+right)
    reflected = (interface+reflected)/(1+interface*reflected)
    return 1-abs(reflected)**2


def exact_matrix_gain(indices, match):
    """At resonance each cell swaps the two fields; discard its common unit phase."""
    e, h = Q(1), match**2
    for n in reversed(indices):
        e, h = h/n, n*e
    return 4*match**2/(e+h)**2


def check_designs(p, q, h):
    c, s = Q(h,p), Q(q,p)
    J, L = 3, 4
    patterns = []
    residual = 0.
    for word in itertools.product((0,1), repeat=L):
        ks = sum(word[1::2])-sum(word[::2])
        ns = tuple(c if bit else Q(1) for bit in word)
        gain = exact_matrix_gain(ns, s)
        assert gain == layer_gain(ks,c,s)
        for sub in (1,4,16):
            residual = max(residual,abs(interface_gain(ns,p,s,subdivisions=sub)-float(gain)))
        patterns.append((sum(word),gain))
    assert exact_matrix_gain([Q(1),Q(1),Q(1),s],s)==1
    all_layouts=list(itertools.product(patterns,repeat=J))
    w0,w1=layer_gain(0,c,s),layer_gain(1,c,s)
    for snr in (Q(0),Q(1,10),Q(3,2),Q(9),Q(50)):
        exact=[Q(0)]*(J*L+1)
        for layout in all_layouts:
            cost=sum(x[0] for x in layout)
            gains=tuple(sorted((x[1] for x in layout),reverse=True))
            exact[cost]=max(exact[cost],power_product(gains,snr))
        for M in range(J*L+1):
            assert max(exact[:M+1])==optimum_product(J,min(M,J),snr,w0,w1)
    assert residual<2e-12
    print(f"p,q,h={p},{q},{h}: all {len(all_layouts)} binary layouts, 13 budgets, 5 SNRs pass; "
          f"gains {w0}, {w1}; interface recursion error <= {residual:.2g}")


def matching_exponent(numerators, p):
    """Laurent series for (1,1) times the transfer product times (1,R)."""
    match=Q(5,3)
    e,h={0:Q(1)},{0:match**2}
    for a in reversed(numerators):
        n=Q(a,p)
        ne,nh=defaultdict(Q),defaultdict(Q)
        for j in e.keys()|h.keys():
            x,y=e.get(j,0),h.get(j,0)
            for sign in (-1,1):
                ne[j+sign*a]+=(x+sign*y/n)/2
                nh[j+sign*a]+=(y+sign*n*x)/2
        e,h=ne,nh
    return {j:e[j]+h[j] for j in e}


def bernstein_denominator(numerators):
    coeff=matching_exponent(numerators,3)
    sq=defaultdict(Q)
    for j,x in coeff.items():
        for k,y in coeff.items():sq[j-k]+=x*y
    assert all(j%2==0 for j in sq)
    degree=max(sq)//2
    # t in [0,1], cos(2x)=-1+t/500. Build T_j by its three-term recurrence.
    previous,cur=[Q(1)],[Q(-1),Q(1,500)]
    power=[sq[0]]+[Q(0)]*degree
    for j in range(1,degree+1):
        assert sq[2*j]==sq[-2*j]
        for k,v in enumerate(cur):
            power[k]+=2*sq[2*j]*v
        nxt=[Q(0)]*(len(cur)+1)
        for k,v in enumerate(cur):
            nxt[k]-=2*v
            nxt[k+1]+=v/250
        for k,v in enumerate(previous):nxt[k]-=v
        previous,cur=cur,nxt
    assert power[0]==4*Q(25,9)/exact_matrix_gain([Q(a,3) for a in numerators],Q(5,3))
    return [sum(power[j]*Q(math.comb(i,j),math.comb(degree,j)) for j in range(i+1))
            for i in range(degree+1)]


def check_band():
    # For |fractional detuning|<=1/50, 1-cos(pi/50) < 1/500.
    assert (Q(22,7)/50)**2/2 < Q(1,500)
    scale=4*Q(25,9)
    binary_upper=max(scale/min(bernstein_denominator(word))
                     for word in itertools.product((3,7),repeat=4))
    relaxed_lower=scale/max(bernstein_denominator((3,3,3,5)))
    assert 0 < binary_upper < Q(91,100) < Q(99,100) < relaxed_lower <= 1
    print(f"Entire +/-2% frequency band: binary T < 0.91 and relaxed witness T > 0.99 "
          f"(Bernstein enclosures approximately {float(binary_upper):.8f}, {float(relaxed_lower):.8f}).")


if __name__=="__main__":
    for triple in ((3,5,7),(5,7,11),(1,3,9)):check_designs(*triple)
    check_band()
    J,c,s,snr=3,Q(7,3),Q(5,3),Q(3)
    relaxed=(1+snr/J)**J
    for M in range(J+1):
        binary=optimum_product(J,M,snr,layer_gain(0,c,s),layer_gain(1,c,s))
        print(f"J=3, SNR=3, M={M}: C_rel={math.log2(relaxed):.8f}, "
              f"C_binary={math.log2(binary):.8f}, gap={math.log2(relaxed/binary):.8f} bits/use")
