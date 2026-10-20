"""Small, safe arithmetic ASTs and a deterministic bounded breadth/beam search.

No eval, learned coordinate map, or application-specific terminals are used.
Constants are exact rational leaves; each binary arithmetic node costs one.
"""
from dataclasses import dataclass
from fractions import Fraction
import numpy as np


@dataclass(frozen=True)
class Expression:
    op: str
    args: tuple

    @classmethod
    def constant(cls, value):
        f=Fraction(value)
        return cls('constant',(f.numerator,f.denominator))

    @classmethod
    def variable(cls, name): return cls('variable',(str(name),))

    @property
    def operations(self):
        return 0 if self.op in ('constant','variable') else len(self.args)-1+sum(a.operations for a in self.args)

    @property
    def text(self):
        if self.op=='variable': return self.args[0]
        if self.op=='constant': return str(Fraction(*self.args))
        return '('+self.op.join(a.text for a in self.args)+')'

    def to_spec(self):
        return {'op':self.op,'args':list(self.args) if self.op in ('constant','variable') else [a.to_spec() for a in self.args]}

    @classmethod
    def from_spec(cls,spec):
        op=spec['op']
        if op not in ('constant','variable','+','-','*','/'):raise ValueError('Unsupported arithmetic operation')
        return cls(op,tuple(spec['args']) if op in ('constant','variable') else tuple(cls.from_spec(a) for a in spec['args']))

    def evaluate(self,coordinates):
        if self.op=='constant':return np.full_like(np.asarray(next(iter(coordinates.values())),dtype=float),float(Fraction(*self.args)))
        if self.op=='variable':return np.asarray(coordinates[self.args[0]],dtype=float)
        a=self.args[0].evaluate(coordinates)
        with np.errstate(all='ignore'):
            for arg in self.args[1:]:
                b=arg.evaluate(coordinates)
                a={'+':np.add,'-':np.subtract,'*':np.multiply,'/':np.divide}[self.op](a,b)
        return a

    def denominators(self):
        result=[]
        if self.op=='/':result.append(self.args[1])
        if self.op not in ('constant','variable'):
            for a in self.args:result.extend(a.denominators())
        return result


def combine(op,a,b):
    if op not in ('+','-','*','/'):raise ValueError(op)
    zero,one=Expression.constant(0),Expression.constant(1)
    if a.op==b.op=='constant':
        x,y=Fraction(*a.args),Fraction(*b.args)
        if op=='/' and y==0:return Expression('/',(a,b))
        return Expression.constant({'+':lambda:x+y,'-':lambda:x-y,'*':lambda:x*y,'/':lambda:x/y}[op]())
    if op=='+' and a==zero:return b
    if op in ('+','-') and b==zero:return a
    if op=='-' and a==b:return zero
    if op=='*' and a==one:return b
    if op in ('*','/') and b==one:return a
    # Do not cancel x/x or 0/x: that would erase a denominator restriction.
    if op in ('+','*'):
        args=[]
        for x in (a,b):args.extend(x.args if x.op==op else (x,))
        return Expression(op,tuple(sorted(args,key=lambda x:x.text)))
    return Expression(op,(a,b))


def enumerate_trees(coordinates,values,*,operators=('+','-','*','/'),
                    literals=(0,1,-1,2,-2,.5,-.5),max_ops=4,beam_width=96,
                    max_unique=12000,callback=None):
    """Enumerate each breadth before pruning it; retain TRAIN-ranked beam per cost.

    The cap can truncate a breadth. Counts explicitly disclose incompleteness;
    no global minimum over trees discarded by the beam is claimed.
    """
    y=np.asarray(values);norm=max(float(np.linalg.norm(y)),np.finfo(float).tiny)
    levels={};seen=set();counts=[];records=[];truncated=False
    def evaluate(e):
        key=e.text
        if key in seen:return None
        if len(seen)>=max_unique:return 'CAP'
        seen.add(key);p=e.evaluate(coordinates)
        loss=float(np.linalg.norm(p-y)/norm) if np.isfinite(p).all() else float('inf')
        record={'id':f'tree_{len(seen):05d}','expression':key,'operation_count':e.operations,
                'fitted_constant_count':0,'train_relative_l2':loss if np.isfinite(loss) else None}
        if callback:record.update(callback(e,record))
        records.append(record)
        return loss,key,e
    terminals=[Expression.variable(k) for k in coordinates]+[Expression.constant(k) for k in literals]
    levels[0]=sorted([evaluate(e) for e in terminals],key=lambda v:(v[0],v[1]))
    counts.append({'operations':0,'evaluated':len(seen),'retained':len(levels[0]),'complete':True})
    for cost in range(1,max_ops+1):
        start=len(seen);pool=[]
        for left_cost in range(cost):
            right_cost=cost-1-left_cost
            for _,_,a in levels.get(left_cost,[]):
                for _,_,b in levels.get(right_cost,[]):
                    for op in operators:
                        if op in ('+','*') and a.text>b.text:continue
                        e=combine(op,a,b)
                        if e.operations!=cost:continue
                        result=evaluate(e)
                        if result=='CAP':truncated=True;break
                        if result is not None:pool.append(result)
                    if truncated:break
                if truncated:break
            if truncated:break
        levels[cost]=sorted(pool,key=lambda v:(v[0],v[1]))[:beam_width]
        counts.append({'operations':cost,'evaluated':len(seen)-start,'retained':len(levels[cost]),'complete':not truncated})
        if truncated:break
    return records,{'unique_evaluated':len(seen),'breadths':counts,'cap_reached':truncated,
                    'beam_pruned':True,'global_tree_minimality_proved':False}
