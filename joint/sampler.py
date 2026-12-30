"""Simulate the adaptive joint protocol with rational Born probabilities.

The quantum preparation interface is emulated from known rational parameters.
A censored sample returns '?' and must never be dropped when reporting results.
"""
import random
from collections import Counter
import argparse
from verify import coefficients, F, mu

class Censored(Exception):
    pass

class Trial:
    def __init__(self, p, q, rng, tails, cap):
        self.p, self.q = p,q
        self.rng, self.tails, self.cap = rng,tails,cap
        self.pairs=0
        self.D=p*(1-q)+(1-p)*q
        self.r=p*(1-q)/self.D if self.D else F(0)
    def coin(self,p):
        assert 0<=p<=1
        return self.rng.randrange(p.denominator)<p.numerator
    def get_pair(self):
        self.pairs+=1
        if self.pairs>self.cap: raise Censored
    def parity(self):
        self.get_pair()
        if self.coin(self.D):
            return 'odd'
        return '11' if self.coin(self.p*self.q/(1-self.D)) else '00'
    def odd_copy(self):
        while self.parity()!='odd':
            pass
    def orient(self):
        self.odd_copy()
        return self.coin(self.r)
    def t_coin(self):
        while True:
            self.odd_copy()
            self.odd_copy()
            # Bell projection success t/2, failure (1-t)/2, retry 1/2.
            if self.rng.randrange(2)==0:
                return self.coin(4*self.r*(1-self.r))
    def draw(self):
        result=self.parity()
        if result!='odd': return result
        # Sample K lazily. The first failure ends this stage.
        k=1
        while self.t_coin():
            if self.coin(F(2,6*k-1)):
                return '11' if self.rng.randrange(2) else '00'
            k+=1
        ell=0
        while True:
            if ell+1>=len(self.tails): raise Censored
            if not self.coin(self.tails[ell+1]/self.tails[ell]):
                break
            ell+=1
        votes=sum(self.orient() for _ in range(2*ell+1))
        return '10' if votes>ell else '01'

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('x',type=F,nargs='?',default=F(1))
    ap.add_argument('y',type=F,nargs='?',default=F(1,5))
    ap.add_argument('--trials',type=int,default=500)
    ap.add_argument('--seed',type=int,default=1729)
    ap.add_argument('--max-pairs',type=int,default=1000)
    ap.add_argument('--max-majority',type=int,default=100)
    args=ap.parse_args()
    if min(args.x,args.y)<0 or min(args.trials,args.max_pairs,args.max_majority)<1:
        ap.error("use nonnegative coordinates and positive limits")
    rng=random.Random(args.seed)
    tails=coefficients(args.max_majority)[-1]
    count=Counter()
    for _ in range(args.trials):
        oracle=Trial(mu(args.x),mu(args.y),rng,tails,args.max_pairs)
        try:
            count[oracle.draw()]+=1
        except Censored:
            count['?']+=1
    assert sum(count.values())==args.trials
    print("Raw capped counts",dict(sorted(count.items())))
    print("Question marks are unresolved. Do not normalize over completed trials.")
if __name__=='__main__':
    main()
