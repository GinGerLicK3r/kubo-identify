"""Exact differential-polynomial reduction for flat two-band optical response.

Optional dependency: SymPy. No fitted coefficients or Hamiltonian samples.
v=|n'|, u=v*kappa, with frame n'=v*t, t'=-v*n+u*b, b'=-u*t.
All coefficients belong to Q(i)(r), r=omega/gap. Derivative jets are formal
independent variables; integration by parts is an exact vector-space quotient.
"""
import sympy as sp
from sympy.polys.domains import QQ_I


class CurveAlgebra:
    def __init__(self, max_weight=6):
        if max_weight != 6:
            raise ValueError('This audited derivation covers weights through six only')
        self.r_symbol=sp.Symbol('r',real=True)
        self.field=QQ_I.frac_field(self.r_symbol)
        self.r=self.field.gens[0]
        self.i=self.field.from_sympy(sp.I)
        self.symbols=sp.symbols('v0:6 u0:6',real=True)
        self.weights=tuple(range(1,7))*2
        self.zero_key=(0,)*12

    def const(self,x):
        c=self.field.from_sympy(sp.sympify(x))
        return {self.zero_key:c} if c else {}

    def variable(self,index):
        key=list(self.zero_key);key[index]=1
        return {tuple(key):self.field.one}

    def add(self,*polys):
        out={}
        for p in polys:
            for key,value in p.items():out[key]=out.get(key,self.field.zero)+value
        return {k:v for k,v in out.items() if v}

    def scale(self,p,c):
        return {k:v*c for k,v in p.items() if v*c}

    def mul(self,a,b):
        out={}
        for ka,va in a.items():
            for kb,vb in b.items():
                key=tuple(x+y for x,y in zip(ka,kb))
                out[key]=out.get(key,self.field.zero)+va*vb
        return {k:v for k,v in out.items() if v}

    def power(self,p,n):
        out=self.const(1)
        for _ in range(n):out=self.mul(out,p)
        return out

    def derivative(self,p):
        out={}
        for key,c in p.items():
            for j,e in enumerate(key):
                if not e:continue
                if j in (5,11):raise ValueError('Derivative exceeds frozen jet order')
                new=list(key);new[j]-=1;new[j+1]+=1;new=tuple(new)
                out[new]=out.get(new,self.field.zero)+e*c
        return {k:v for k,v in out.items() if v}

    def expression(self,p):
        return sp.Add(*[self.field.to_sympy(c)*sp.prod(s**e for s,e in zip(self.symbols,key)) for key,c in p.items()])

    def monomials(self,weight):
        out=[]
        def visit(j,left,key):
            if j==12:
                if left==0:out.append(tuple(key))
                return
            for e in range(left//self.weights[j]+1):visit(j+1,left-e*self.weights[j],key+[e])
        visit(0,weight,[])
        return out

    def ibp_reducer(self,weight):
        keys=self.monomials(weight);primitives=self.monomials(weight-1)
        relations=[self.derivative({key:self.field.one}) for key in primitives]
        matrix=sp.Matrix([[self.field.to_sympy(p.get(k,self.field.zero)) for k in keys] for p in relations])
        reduced,pivots=matrix.row_join(sp.eye(len(primitives))).rref()
        rows=[(j,p) for j,p in enumerate(pivots) if p<len(keys)]
        def normal_form(poly):
            result=dict(poly);boundary={}
            for row,pivot in rows:
                c=poly.get(keys[pivot],self.field.zero)
                if not c:continue
                for j,k in enumerate(keys):
                    value=self.field.from_sympy(reduced[row,j])
                    if value:result[k]=result.get(k,self.field.zero)-c*value
                for j,k in enumerate(primitives):
                    value=self.field.from_sympy(reduced[row,len(keys)+j])
                    if value:boundary[k]=boundary.get(k,self.field.zero)+c*value
            return ({k:v for k,v in result.items() if v},{k:v for k,v in boundary.items() if v})
        return normal_form,dict(monomials=len(keys),total_derivative_rank=len(rows),quotient_dimension=len(keys)-len(rows))

    def invariants(self):
        v,vp,vpp=(self.variable(j) for j in range(3));u,up=self.variable(6),self.variable(7)
        v2=self.power(v,2)
        g=self.scale(v2,self.field(1)/4)
        gp=self.scale(self.mul(v,vp),self.field(1)/2)
        q=self.scale(self.add(self.power(v,4),self.power(vp,2),self.mul(v2,self.power(u,2))),self.field(1)/4)
        tangent=self.add(vpp,self.scale(self.power(v,3),-1),self.scale(self.mul(v,self.power(u,2)),-1))
        normal=self.add(self.scale(self.mul(vp,u),2),self.mul(v,up))
        rr=self.scale(self.add(self.scale(self.mul(v2,self.power(vp,2)),9),self.power(tangent,2),self.power(normal,2)),self.field(1)/4)
        chi=self.scale(self.add(self.mul(self.mul(self.power(v,3),vp),u),self.scale(self.mul(self.power(v,4),up),-1)),self.field(1)/4)
        return {'g':g,'gprime':gp,'Q':q,'R':rr,'chi':chi}

    def responses(self):
        v,u=self.variable(0),self.variable(6)
        a,b,c=self.const(-1),{},{}
        currents={};checks=[]
        for n in range(1,6):
            L=self.add(self.derivative(a),self.scale(self.mul(v,b),-1))
            T=self.add(self.derivative(b),self.mul(v,a),self.scale(self.mul(u,c),-1))
            B=self.add(self.derivative(c),self.mul(u,b))
            d=1-n*n*self.r*self.r
            a=self.scale(L,self.i/(n*self.r))
            b=self.scale(self.add(self.scale(T,-self.i*n*self.r),self.scale(B,-1)),1/d)
            c=self.scale(self.add(T,self.scale(B,-self.i*n*self.r)),1/d)
            # Verify the original matrix equations, not a sampled evaluation.
            residuals=[self.add(self.scale(a,n*self.r),self.scale(L,-self.i)),
                self.add(self.scale(b,n*self.r),self.scale(c,self.i),self.scale(T,-self.i)),
                self.add(self.scale(c,n*self.r),self.scale(b,-self.i),self.scale(B,-self.i))]
            checks.append(dict(order=n,exact_zero=all(not p for p in residuals)))
            currents[n]=self.scale(self.mul(v,b),-self.field(1)/2)
        return currents,checks

    def decompose(self,current,basis,weight):
        reduce,diagnostics=self.ibp_reducer(weight)
        target,boundary=reduce(current)
        reduced=[reduce(p) for p in basis.values()]
        keys=sorted(set(target).union(*(set(p) for p,_ in reduced)))
        matrix=sp.Matrix([[self.field.to_sympy(p.get(k,self.field.zero)) for p,_ in reduced] for k in keys])
        _,independent_rows=matrix.T.rref()
        rank=len(independent_rows)
        if rank!=len(basis):raise ValueError('Geometric basis is dependent modulo total derivatives')
        small=matrix[list(independent_rows),:]
        inverse=small.inv()
        coefficients=[]
        for j in range(len(basis)):
            coefficients.append(sum((self.field.from_sympy(inverse[j,i])*target.get(keys[row],self.field.zero)
                                     for i,row in enumerate(independent_rows)),self.field.zero))
        remainder=dict(target);certificate=dict(boundary)
        for coefficient,(normal,primitive) in zip(coefficients,reduced):
            remainder=self.add(remainder,self.scale(normal,-coefficient))
            certificate=self.add(certificate,self.scale(primitive,-coefficient))
        local_difference=self.add(current,*(self.scale(p,-c) for p,c in zip(basis.values(),coefficients)))
        exact=self.add(local_difference,self.scale(self.derivative(certificate),-1))
        return dict(coefficients={name:sp.factor(self.field.to_sympy(c)) for name,c in zip(basis,coefficients)},
            certificate=self.expression(certificate),normal_remainder=self.expression(remainder),
            certificate_remainder=self.expression(exact),
            passed=not remainder and not exact,diagnostics=dict(diagnostics,geometry_rank=rank))
