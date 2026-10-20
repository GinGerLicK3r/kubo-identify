"""Reusable bounded symbolic identification; numerical recovery is not a proof."""
from typing import Protocol


class SymbolicDistiller(Protocol):
    def fit(self,coefficient_function,domain,config): ...


class UnimplementedSymbolicDistiller:
    def fit(self,coefficient_function,domain,config):
        raise NotImplementedError('No validated generic symbolic distillation backend is available')


from dataclasses import dataclass,field
import numpy as np
from .expression_trees import Expression,enumerate_trees
from .rational_reconstruction import (degree_schedule,fit_rational,predict_rational,
    rational_expressions,canonicalize,RationalSolveRejected)
from qgeom.validation.symbolic_validation import coefficient_metrics,raw_domain_mesh,pole_screen,accepted,pareto_frontier,absolute_term_scale
from qgeom.validation.symbolic_validation import require_domain


@dataclass
class SymbolicCandidate:
    expression_ast: Expression
    variable_names: tuple
    domain_conditions: dict
    metrics: dict=field(default_factory=dict)
    provenance: dict=field(default_factory=dict)
    status: str='symbolic_candidate'
    latex: str=''

    @property
    def expression_text(self):return self.expression_ast.text
    @property
    def expression(self):return self.expression_text
    @property
    def operation_count(self):return self.expression_ast.operations
    def predict(self,coordinates):
        if self.status not in ('symbolic_candidate','prospectively_tested','rejected_candidate'):raise ValueError('Unsupported validity status')
        arrays={n:np.asarray(coordinates[n],dtype=float) for n in self.variable_names}
        require_domain(arrays,self.domain_conditions)
        result=self.expression_ast.evaluate(arrays)
        if not np.isfinite(result).all():raise ValueError('Nonfinite expression / denominator zero')
        return result
    def to_spec(self):
        return {'expression_ast':self.expression_ast.to_spec(),'expression_text':self.expression_text,'latex':self.latex,
                'variable_names':list(self.variable_names),'domain_conditions':self.domain_conditions,'metrics':self.metrics,
                'provenance':self.provenance,'status':self.status,'operation_count':self.operation_count}
    @classmethod
    def from_spec(cls,s):return cls(Expression.from_spec(s['expression_ast']),tuple(s['variable_names']),s['domain_conditions'],s['metrics'],s['provenance'],s['status'],s['latex'])


class SymbolicExpressionSearch:
    """Independent per-call tables; optional response callback returns raw gates.

    fit returns the simplest eligible candidate or None. All examined candidates,
    including rejected fits, remain in diagnostics/frontier; no test table fits.
    """
    def __init__(self,*,operators=('+','-','*','/'),tree_max_ops=4,beam_width=96,
                 max_unique=12000,rational_degree_budget=None,acceptance=None,domain_bounds=None,
                 numerical_noise_relative=1e-12):
        self.operators=operators;self.tree_max_ops=tree_max_ops;self.beam_width=beam_width;self.max_unique=max_unique
        self.schedule=rational_degree_budget;self.acceptance=acceptance or {'coefficient':1e-8,'response':1e-6}
        self.domain_bounds=domain_bounds;self.noise=numerical_noise_relative
        self.diagnostics=[];self.candidates={};self.frontier=[];self.tree_counts={}

    def fit(self,*,raw_coordinates,coefficient_values,development_coordinates,development_values,
            name='coefficient',response_evaluator=None,method='both',progress=None):
        self.diagnostics=[];self.candidates={};self.frontier=[];self.tree_counts={}
        x={k:np.asarray(v,dtype=float) for k,v in raw_coordinates.items()};dx={k:np.asarray(development_coordinates[k],dtype=float) for k in x}
        y=np.asarray(coefficient_values);dy=np.asarray(development_values);rms=float(np.sqrt(np.mean(y*y)))
        bounds=self.domain_bounds or {k:(float(v.min()),float(v.max())) for k,v in x.items()}
        mesh=raw_domain_mesh(bounds);probe={k:np.concatenate((x[k],dx[k],mesh[k])) for k in x}
        def evaluate(ast,row,latex='',provenance=None):
            pred,dp=ast.evaluate(x),ast.evaluate(dx)
            tm,dm=coefficient_metrics(pred,y,rms),coefficient_metrics(dp,dy,rms)
            denominator_checks=[]
            for denominator in ast.denominators():
                values=denominator.evaluate(probe)
                denominator_checks.append(pole_screen(values,absolute_term_scale(denominator,probe)))
            finite_probe=bool(np.isfinite(ast.evaluate(probe)).all())
            poles={'passed':finite_probe and all(d['passed'] for d in denominator_checks),'checks':denominator_checks,
                   'probe_count':len(next(iter(probe.values()))),'kind':'numerical pole screen, not a proof'}
            response=response_evaluator(pred,dp,False) if response_evaluator and tm['finite'] and dm['finite'] else None
            passed=accepted(tm,dm,poles,response,self.acceptance['coefficient'],self.acceptance['response'])
            if response_evaluator and response is None:passed=False
            item=dict(row,train_relative_l2=tm['relative_l2'],development_relative_l2=dm['relative_l2'],
                      operation_count=ast.operations,expression=ast.text,train_metrics=tm,development_metrics=dm,
                      pole_screen=poles,response=response,accepted=passed)
            candidate=SymbolicCandidate(ast,tuple(x),{'bounds':bounds,'unvaried_parameters_not_inferred':True,'numerical_pole_screen_only':True},
                item,{'name':name,'fit_role':'TRAIN','selection_role':'EXPOSED_DEVELOPMENT',**(provenance or {})},
                'symbolic_candidate' if passed else 'rejected_candidate',latex or ast.text)
            # Store ASTs for frontier and detailed response reporting; complete diagnostics persist separately.
            self.candidates[row['id']]=candidate
            return item
        if method in ('trees','both'):
            def callback(ast,row):
                item=evaluate(ast,dict(row,method='arithmetic_tree',condition=1.))
                return {k:v for k,v in item.items() if k not in row}
            rows,self.tree_counts=enumerate_trees(x,y,operators=self.operators,max_ops=self.tree_max_ops,
                beam_width=self.beam_width,max_unique=self.max_unique,callback=callback)
            self.diagnostics.extend(rows)
            if progress:progress(self)
        if method in ('rational','both'):
            schedule=self.schedule if self.schedule is not None else degree_schedule(len(x))
            for p,q in schedule:
                identity=f'rational_p{p}_q{q}'
                base={'id':identity,'method':'raw_polynomial_rational','p':p,'q':q}
                try:model=fit_rational(x,y,p,q)
                except RationalSolveRejected as exc:
                    self.diagnostics.append(dict(base,accepted=False,rejected_reason=str(exc),solver=exc.diagnostics))
                    if progress:progress(self)
                    continue
                numeric,recognized,recognition=rational_expressions(model,noise_relative=self.noise)
                base.update(fitted_constant_count=model['fit_parameter_count'],condition=model['condition'],solver=model['solver'])
                numeric_row=evaluate(numeric,dict(base,id=identity+'_numeric'),provenance={'fitted_model':model})
                # Canonical algebra is applied after fitting, and each changed expression is independently retested.
                if numeric_row['train_relative_l2'] is not None and numeric_row['train_relative_l2']<1e-6:
                    recognized,latex,simplification=canonicalize(recognized)
                else:latex=recognized.text;simplification={'method':'canonical arithmetic AST; no exact factor claim for inaccurate fits'}
                recognized_row=evaluate(recognized,dict(base,id=identity+'_recognized'),latex,
                    {'fitted_model':model,'recognition':recognition,'simplification':simplification})
                recognized_row['recognition_retested']=True
                self.diagnostics.extend((numeric_row,recognized_row))
                if progress:progress(self)
        self.frontier=pareto_frontier(self.diagnostics)
        eligible=[r for r in self.diagnostics if r.get('accepted')]
        if not eligible:return None
        best=min(eligible,key=lambda r:(r['operation_count'],r['fitted_constant_count'],r['development_relative_l2'],r['id']))
        return self.candidates[best['id']]


class TieredRationalSearch:
    """Opt-in numeric screening and whole-degree-tier selection.

    This reuses fit_rational without duplicating a solver. The existing tree/
    optical search and its defaults are unchanged. A caller checkpoints the
    returned records and chooses when to advance to the next complete tier.
    """
    def __init__(self,*,schedule,domain_conditions,domain_probes,refinements=2,
                 rank_relative=1e-12,condition_max=1e10,relative_limit=1e-8,
                 pointwise_limit=1e-6,pole_tolerance=1e-10):
        self.schedule=[tuple(pq) for pq in schedule]
        self.domain=domain_conditions
        self.probes=require_domain(domain_probes,domain_conditions)
        self.options=dict(refinements=refinements,rank_relative=rank_relative,condition_max=condition_max)
        self.relative_limit=relative_limit;self.pointwise_limit=pointwise_limit;self.pole_tolerance=pole_tolerance

    def metrics_pass(self,metrics):
        return bool(metrics['finite'] and metrics['relative_l2']<=self.relative_limit
            and metrics['maximum_stabilized_relative']<=self.pointwise_limit)

    def screen_model(self,model,train,values,development,development_values):
        prediction,_,_=predict_rational(model,train)
        dev_prediction,_,_=predict_rational(model,development)
        tm=coefficient_metrics(prediction,values,model['train_rms'])
        dm=coefficient_metrics(dev_prediction,development_values,model['train_rms'])
        pole=dict(passed=False,performed=False,reason='Coefficient gates failed; no expensive probe evaluation')
        if self.metrics_pass(tm) and self.metrics_pass(dm):
            probe={n:np.concatenate((train[n],development[n],self.probes[n])) for n in train}
            pv,q,scale=predict_rational(model,probe)
            pole=pole_screen(q,scale,tolerance=self.pole_tolerance)
            pole.update(performed=True,probe_count=len(q),finite_predictions=bool(np.isfinite(pv).all()))
            pole['passed']=pole['passed'] and pole['finite_predictions']
        return dict(train_metrics=tm,development_metrics=dm,pole_screen=pole,
            eligible=self.metrics_pass(tm) and self.metrics_pass(dm) and pole['passed'])

    def fit_pair(self,train,values,development,development_values,p,q):
        if (p,q) not in self.schedule:raise ValueError('Degree pair outside frozen schedule')
        require_domain(train,self.domain);require_domain(development,self.domain)
        row=dict(id=f'rational_p{p}_q{q}',p=p,q=q,total_degree=p+q,fit_role='TRAIN',
            selection_role='EXPOSED_DEVELOPMENT',domain_conditions=self.domain)
        try:model=fit_rational(train,values,p,q,**self.options)
        except RationalSolveRejected as exc:
            return dict(row,eligible=False,rejected_reason=str(exc),solver=exc.diagnostics)
        return dict(row,model=model,parameter_count=model['fit_parameter_count'],condition=model['condition'],
            **self.screen_model(model,train,values,development,development_values))

    @staticmethod
    def select_tier(records):
        """Caller supplies one complete frozen tier, never a first-passing pair."""
        if len({r['total_degree'] for r in records})!=1:raise ValueError('One complete tier required')
        eligible=[r for r in records if r['eligible']]
        return min(eligible,key=lambda r:(r['parameter_count'],r['development_metrics']['relative_l2'],
            r['condition'],r['id'])) if eligible else None

    def screen_expression(self,expression,train,values,development,development_values,train_rms):
        tm=coefficient_metrics(expression.evaluate(train),values,train_rms)
        dm=coefficient_metrics(expression.evaluate(development),development_values,train_rms)
        probe={n:np.concatenate((train[n],development[n],self.probes[n])) for n in train}
        checks=[pole_screen(e.evaluate(probe),absolute_term_scale(e,probe),tolerance=self.pole_tolerance)
            for e in expression.denominators()]
        finite=bool(np.isfinite(expression.evaluate(probe)).all())
        pole=dict(passed=finite and all(c['passed'] for c in checks),finite_predictions=finite,
            checks=checks,probe_count=len(next(iter(probe.values()))),kind='numerical screen; not a proof')
        return dict(train_metrics=tm,development_metrics=dm,pole_screen=pole,
            eligible=self.metrics_pass(tm) and self.metrics_pass(dm) and pole['passed'])

    def finalize(self,row,train,values,development,development_values,*,noise_relative=1e-12):
        """Convert one selected numeric model, retest optional constant proposals.

        No exact symbolic canonicalization is required or invoked here. Both ASTs
        use raw input variables and are saved, even if recognition is rejected.
        """
        model=row['model']
        original,recognized,recognition=rational_expressions(model,noise_relative=noise_relative,
            max_denominator=100000,recognize_constants=bool(row['eligible']))
        om=self.screen_expression(original,train,values,development,development_values,model['train_rms'])
        rm=self.screen_expression(recognized,train,values,development,development_values,model['train_rms']) if recognized is not None else None
        comparable=bool(om['eligible'] and rm is not None and rm['eligible'] and all(
            rm[role]['relative_l2']<=max(2*om[role]['relative_l2'],1e-10)
            for role in ('train_metrics','development_metrics')))
        recognition.update(performed=recognized is not None,retested=recognized is not None,
            replacement_accepted=comparable,original_metrics=om,proposal_metrics=rm)
        chosen=recognized if comparable else original;metrics=rm if comparable else om
        candidate=SymbolicCandidate(chosen,tuple(train),self.domain,metrics,
            dict(fitted_model=model,fit_role='TRAIN',selection_role='EXPOSED_DEVELOPMENT',
                numeric_original_ast=original.to_spec(),recognition=recognition,
                simplification='AST canonical arithmetic only; exact SymPy factoring not attempted'),
            status='symbolic_candidate' if metrics['eligible'] else 'rejected_candidate',latex=chosen.text)
        return dict(candidate=candidate.to_spec(),original_expression=original.to_spec(),
            recognized_expression=recognized.to_spec() if recognized is not None else None,recognition=recognition,
            selected_id=row['id'],eligible=metrics['eligible'])
