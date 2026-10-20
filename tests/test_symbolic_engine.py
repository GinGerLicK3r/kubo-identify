"""Synthetic scalar algebra and access controls; no optical coefficient fixture."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
from qgeom.discovery.expression_trees import Expression as E,combine,enumerate_trees
from qgeom.discovery.rational_reconstruction import fit_rational,predict_rational,rational_expressions,canonicalize,RationalSolveRejected,degree_schedule
from qgeom.discovery.symbolic import SymbolicExpressionSearch,SymbolicCandidate
from qgeom.validation.symbolic_validation import pole_screen,coefficient_metrics,accepted
from qgeom.validation.freeze import freeze_record
from qgeom.benchmarks.optical_tensor.symbolic_distillation import ROOT,WORK,DISCOVERY,ExposedLoader,stage_access,read,sha


class SymbolicEngineTests(unittest.TestCase):
    def setUp(self):
        rng=np.random.default_rng(927)
        self.x={'x':rng.uniform(.3,1.8,90),'y':rng.uniform(.4,1.7,90)}
        self.dev={'x':rng.uniform(.3,1.8,35),'y':rng.uniform(.4,1.7,35)}

    def test_01_constant_add_multiply_quotient_and_operation_count(self):
        x={'x':np.linspace(.3,2,35)}
        for y,operations in [(np.full(35,2.),0),(x['x']+1,1),(x['x']*x['x'],1),(1/x['x'],1)]:
            rows,_=enumerate_trees(x,y,max_ops=1,max_unique=1000)
            matches=[r for r in rows if r['train_relative_l2'] is not None and r['train_relative_l2']<1e-13]
            self.assertEqual(min(r['operation_count'] for r in matches),operations)

    def test_02_two_operations_and_non_greedy_search(self):
        x,y=E.variable('x'),E.variable('y');expression=combine('+',x,combine('/',x,y))
        self.assertEqual(expression.operations,2)
        coordinates={k:v.copy() for k,v in self.x.items()};coordinates['y']+=2
        target=expression.evaluate(coordinates)
        rows,_=enumerate_trees(coordinates,target,max_ops=2,max_unique=12000)
        self.assertTrue(any(r['train_relative_l2'] is not None and r['train_relative_l2']<1e-13 and r['operation_count']==2 for r in rows))
        possible=[]
        terminals=[x,y]+[E.constant(c) for c in (0,1,-1,2,-2,.5,-.5)]
        for a in terminals:
            for b in terminals:
                for op in ('+','-','*','/'):
                    e=combine(op,a,b);pred=e.evaluate(coordinates)
                    if e.operations==1 and np.isfinite(pred).all():possible.append((np.linalg.norm(pred-target),e.text,e))
        greedy=min(possible,key=lambda t:(t[0],t[1]))[2]
        best=float('inf')
        for terminal in terminals:
            for op in ('+','-','*','/'):
                for a,b in ((greedy,terminal),(terminal,greedy)):
                    pred=combine(op,a,b).evaluate(coordinates)
                    if np.isfinite(pred).all():best=min(best,float(np.linalg.norm(pred-target)))
        self.assertGreater(best,1e-6)

    def test_03_unknown_two_variable_rational_recovery(self):
        def f(d):return (1.7+.3*d['x']-.2*d['y']+.4*d['x']*d['y'])/(2+.2*d['x']**2+.3*d['y'])
        model=fit_rational(self.x,f(self.x),2,2)
        prediction,_,_=predict_rational(model,self.dev)
        np.testing.assert_allclose(prediction,f(self.dev),rtol=1e-10,atol=1e-11)
        self.assertEqual(len(model['solver']),3)
        self.assertTrue(all(r['rank']==r['unknowns'] for r in model['solver']))
        self.assertAlmostEqual(float(predict_rational(model,{n:np.array([v]) for n,v in zip(model['variable_names'],model['anchor'])})[1][0]),1.)

    def test_04_high_degree_interpolant_rejected_on_development(self):
        x=np.linspace(-.8,.8,5);v=np.linspace(-.7,.7,12)
        def truth(t):return 2+t+10*np.prod(t[:,None]-x,axis=1)
        learner=SymbolicExpressionSearch(rational_degree_budget=[(4,0)],domain_bounds={'x':[-1,1]})
        winner=learner.fit(raw_coordinates={'x':x},coefficient_values=truth(x),development_coordinates={'x':v},development_values=truth(v),method='rational')
        self.assertIsNone(winner);self.assertLess(learner.diagnostics[0]['train_relative_l2'],1e-12)
        self.assertGreater(learner.diagnostics[0]['development_relative_l2'],1e-3)

    def test_05_pole_zero_near_zero_and_sign_crossing_rejected(self):
        for q in (np.array([1,0,2]),np.array([1,1e-13,2]),np.array([-1,.2,1])):
            self.assertFalse(pole_screen(q,np.ones(3))['passed'])
        self.assertTrue(pole_screen(np.array([1,2,3]),np.ones(3))['passed'])

    def test_06_nonidentifiable_and_ill_conditioned_rejected(self):
        with self.assertRaises(RationalSolveRejected):fit_rational(self.x,np.ones(90),1,1)
        with self.assertRaises(RationalSolveRejected):fit_rational(self.x,self.x['x']+.3*self.x['y'],1,0,condition_max=1.01)

    def test_07_scale_restore_and_serialization(self):
        target=1e7*(2+.3*self.x['x'])/(3+.2*self.x['y'])
        model=fit_rational(self.x,target,1,1);numeric,recognized,_=rational_expressions(model)
        expression,latex,_=canonicalize(recognized)
        c=SymbolicCandidate(expression,('x','y'),{'bounds':{'x':[.3,1.8],'y':[.4,1.7]}},latex=latex)
        restored=SymbolicCandidate.from_spec(json.loads(json.dumps(c.to_spec())))
        np.testing.assert_array_equal(c.predict(self.x),restored.predict(self.x))
        np.testing.assert_allclose(c.predict(self.x),target,rtol=1e-8)
        np.testing.assert_allclose(numeric.evaluate(self.x),target,rtol=1e-10)

    def test_08_loss_improvement_is_not_acceptance(self):
        y=np.arange(1.,8.);bad=coefficient_metrics(y*1.0001,y,4.)
        self.assertFalse(accepted(bad,bad,{'passed':True}))
        good=coefficient_metrics(y,y,4.)
        self.assertFalse(accepted(good,good,{'passed':True},{'finite':True,'maximum':1e-4}))

    def test_09_independent_searches_no_shared_fitted_parameters(self):
        learner=SymbolicExpressionSearch(rational_degree_budget=[(1,0)],domain_bounds={'x':[.3,1.8],'y':[.4,1.7]})
        def fit(a,b,name):return learner.fit(raw_coordinates=self.x,coefficient_values=a,
            development_coordinates=self.dev,development_values=b,name=name,method='rational').to_spec()
        a=fit(2+self.x['x'],2+self.dev['x'],'table_A')
        fit(7+5*self.x['y'],7+5*self.dev['y'],'table_B_changed')
        self.assertEqual(a,fit(2+self.x['x'],2+self.dev['x'],'table_A'))

    def test_10_sealed_inputs_and_failed_freeze_no_back_door(self):
        loader=ExposedLoader(read(ROOT/'configs/OPTICAL_SYMBOLIC_T001.json'))
        with patch('numpy.load',side_effect=AssertionError('Unauthorized IO')) as mocked:
            for role in ('spectral_final','fresh_jet','periodic_final','OPT_F1','../train','online_answer'):
                with self.assertRaises(PermissionError):loader.load(role)
            self.assertEqual(mocked.call_count,0)
        with tempfile.TemporaryDirectory(dir=Path(os.environ['QGEOM_OUTPUT_DIR'])) as tmp:
            p=Path(tmp)
            for role in ('spectral_final','fresh_jet','periodic_final'):
                with self.assertRaises(PermissionError):stage_access(role,p)
            freeze_record(p/DISCOVERY,{'task_id':'OPTICAL_SYMBOLIC_T001','both_passed':False,'candidates':{}})
            for role in ('spectral_final','fresh_jet','periodic_final'):
                with self.assertRaises(PermissionError):stage_access(role,p)

    def test_11_existing_smoke_evidence_reused_without_prefreeze_kubo_calls(self):
        # The stronger no-new-microscopic-labels-before-freeze rule rules out
        # rerunning raw smoke kernels. Execute evidence/hash smoke checks instead.
        plan=read(WORK/'symbolic_search_config.json')
        for item in plan['cached_smokes']:
            self.assertEqual(sha(ROOT/item['path']),item['sha256'])
            text=(ROOT/item['path']).read_text(encoding='utf-8')
            self.assertIn(item['required_text'],text)
        old=read(WORK/'prior_source_hashes.json')
        for name in plan['smoke_source_paths']:self.assertEqual(sha(ROOT/name),old[name])

    def test_12_generic_import_isolation(self):
        from qgeom.validation.audits import import_graph,boundary_violations
        graph=import_graph(ROOT/'src/qgeom');self.assertEqual(boundary_violations(graph),[])
        for name in ('symbolic','expression_trees','rational_reconstruction'):
            pending=list(graph['qgeom.discovery.'+name]);seen=set()
            while pending:
                v=pending.pop()
                if v in seen:continue
                seen.add(v);pending.extend(graph.get(v,[]))
            self.assertFalse(any(v.startswith(('qgeom.benchmarks','qgeom.observables','qgeom.geometry')) for v in seen))
        bad=dict(graph);bad['qgeom.discovery.symbolic']=['qgeom.benchmarks.optical_tensor.observable']
        self.assertTrue(boundary_violations(bad))

    def test_13_search_caps_and_exact_common_factor_simplification(self):
        schedule=degree_schedule();self.assertEqual(len(schedule),35)
        self.assertEqual(schedule[0],(0,0));self.assertNotIn((5,5),schedule)
        x=E.variable('x');e=combine('/',combine('*',combine('+',x,E.constant(1)),combine('+',x,E.constant(2))),combine('+',x,E.constant(1)))
        reduced,_,_=canonicalize(e);self.assertEqual(reduced.operations,1)
        rows,count=enumerate_trees(self.x,self.x['x'],max_unique=99)
        self.assertEqual(len(rows),99);self.assertTrue(count['cap_reached'])


if __name__=='__main__':unittest.main()
