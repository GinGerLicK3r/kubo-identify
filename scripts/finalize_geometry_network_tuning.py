"""Package saved results and verify hashes; no numerical scientific work."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
FIRST=ROOT/'workflow/work/Q1_GEOMETRY_NN_TUNE/tune-01'
FINAL=ROOT/'workflow/work/Q1_GEOMETRY_NN_REFINE/refine-01'

def read(path):
    return json.loads(path.read_text(encoding='utf-8'))

def write(path,value):
    path.write_text(json.dumps(value,indent=2)+'\n',encoding='utf-8')

def main():
    result=read(FINAL/'results.json')
    verified=[]
    for directory in (FIRST,FINAL):
        freeze=read(directory/'model_freeze.json')
        for name,record in freeze['models'].items():
            path=directory/'models'/name/'checkpoint.pt'
            actual=hashlib.sha256(path.read_bytes()).hexdigest()
            assert actual==record['checkpoint_sha256'],str(path)
            verified.append(str(path.relative_to(ROOT)))
    selected=result['selected_architecture']
    seed=result['selected_seed']
    key=f'{selected}_{seed}'
    rows={r['split']:r for r in result['all_seed_scores'] if r['model']==selected and r['seed']==seed}
    before=result['pre_refinement_on_same_fresh_tests'][key]
    table=[]
    for name,metrics in result['summary'].items():
        record=result['models'][f'{name}_1202101']
        table.append(f"{name:24} {record['parameters']:5} {metrics['id']['response_pct']['mean']:9.4f} {metrics['id']['tilt_coefficient_pct']['mean']:11.4f} {metrics['lower_scale']['response_pct']['mean']:10.4f} {metrics['higher_scale']['response_pct']['mean']:10.4f}")
    paired=[]
    for split in ('id','lower_scale','higher_scale'):
        a,b=before[split],rows[split]
        paired.append(f"{split:14} {a['response_pct']:10.4f} {b['response_pct']:10.4f} {a['tilt_coefficient_pct']:12.4f} {b['tilt_coefficient_pct']:12.4f}")
    state_path=ROOT/'workflow/state.json'
    state=read(state_path)
    consumed=sum(state['per_task_consumption'][task]['numerical_subprocess_seconds'] for task in ('Q1_GEOMETRY_NN_TUNE','Q1_GEOMETRY_NN_REFINE'))
    report=f'''GEOMETRY-AWARE NETWORK TUNING -- 2026-12-02

Outcome
The validation-selected model is a 3 -> 32 -> 32 -> 4 SiLU MLP (1,316
trainable parameters), seed {seed}. Its final fresh-test in-domain response
error is {rows['id']['response_pct']:.4f}%; the two energy-dependent coefficient
channels have joint error {rows['id']['tilt_coefficient_pct']:.4f}%.
Longer quasi-Newton optimization produced the clearest improvement. Extra
layers/width and residual blocks did not consistently improve this benchmark.
This is a two-seed pilot, not a statistically established architecture ranking.

What the network learns
z=(Delta,Sx,Sy) -> C_theta(z)=(C1,C2,C3,C4), and
  y_hat = C1*gxy + C2*gxx + C3*Dx_gxy + C4*Dy_gxx.
All affine weights and biases are trained; the named geometric objects are
supplied. No inverse-gap input or analytical coefficient teacher is used.
The known source coefficients (Sx/Delta,-Sy/Delta,-1,0) are used only for
post-freeze error evaluation, never for training or model selection.
This run improves a numerical coefficient function; it does not recover a
certified symbolic expression or establish superiority over supplied-library
sparse regression. The existing sparse baseline is preserved.

Controlled architecture/training comparison
Identical train/validation data, two paired seeds (1202101,1202102), common
normalization and optimization schedule across seven arms. The warm-start
arm starts from the original NN001 weights, exactly reparameterized to the
new normalizations; the pretraining prediction equality check passed.
Training: 1,000 mini-batch Adam steps, cosine learning rate 0.003 -> 0.0003,
gradient clipping at 5, then up to 80 L-BFGS iterations in the first pass.
Continuation: up to 1,000 further full-batch L-BFGS iterations per fit,
8 seconds per fit, early stopping after eight stale validation blocks.
No fit was selected using test response or source coefficient error.
Architecture selection uses mean validation response across the two seeds;
the checkpoint uses the lower-validation seed within that architecture.

Final comparison: means across TWO seeds, all errors in percent
Model                    Params   ID resp   ID coeff     Low resp  High resp
{chr(10).join(table)}

The tomography arm uses C_hat=G^+ y at each shared spectrum, inferred from
eight training geometries and independent Kubo labels. It has the same
architecture and paired initialization as the 2x32 tanh baseline. Training
rank is four at every point. It improved coefficient recovery in the short
first pass but was not the best arm after the full continuation.

Matched before/after: SELECTED SiLU checkpoint, identical fresh final tests
Split           Resp before  Resp after  Coeff before  Coeff after
{chr(10).join(paired)}
Here 'before' means after the first 1,000 Adam + 80 L-BFGS pass, not the old
historical network. All prior checkpoints were evaluated on the same fresh
final tests for this comparison. The ratio is not a standalone SiLU effect.

Detailed selected-model in-domain coefficient errors
C1: {rows['id']['c1_pct']:.4f}%; C2: {rows['id']['c2_pct']:.4f}%; C3: {rows['id']['c3_pct']:.4f}%.
C4 has true value zero, so its RMS absolute error is {rows['id']['c4_rms']:.8g},
not a relative percentage. Joint coefficient error in the tables means
100*||predicted(C1,C2)-true(C1,C2)||_F/||true(C1,C2)||_F; it avoids hiding
errors in the small energy-dependent terms behind the constant C3=-1.
Response error is 100*sqrt(mean_h[||yhat_h-y_h||_2^2/||y_h||_2^2]).

Data, independence and limits
Training: 512 momenta x 8 geometries = 4,096 scalar Kubo labels.
Validation: 256 momenta x 4 geometries = 1,024 scalar labels.
Each final test regime: 512 fresh momenta x 8 fresh geometries = 4,096 labels.
Each momentum row represents a different global Hamiltonian's spectral
parameters at that momentum. These are pointwise tests, not a converged BZ
integral for one Hamiltonian. Geometry comes from numerical projector finite
differences on a 256x256 grid; labels come from independent matrix Kubo code.
The geometries are smooth globally parametrized angular textures, not a
general arbitrary-Hamiltonian or topological-family test.

Training and ID gap-scale proposals: 0.65--1.35; lower: 0.40--0.55;
higher: 1.60--1.90. Actual Delta is outside the observed training range for
{100*result['test_checks']['id']['fraction_gap_outside_observed_training_range']:.2f}% of ID, {100*result['test_checks']['lower_scale']['fraction_gap_outside_observed_training_range']:.2f}% of lower-scale,
and {100*result['test_checks']['higher_scale']['fraction_gap_outside_observed_training_range']:.2f}% of higher-scale samples.
The selected model's extrapolation errors remain material. SiLU did not win
every extrapolation comparison; model choice was based on ID validation.

There is no added measurement noise. Known coefficients with numerical
geometry give {rows['id']['reference_with_numerical_geometry_pct']:.4f}% response discrepancy on ID tests;
this is a finite-difference diagnostic, not a rigorous lower error bound.
Analytic geometry reproduces the independent Kubo labels to about
{rows['id']['reference_with_analytic_geometry_pct']:.2g}% but was used only after freezing.

The first-pass tests are exposed. Longer training was motivated by validation
curves that were still decreasing; final test textures (seed 1202203), disjoint
momenta (permutation entries 1280:1792), and spectra were frozen before this
continuation, and final labels evaluated only after all checkpoints froze.
All final tests are now exposed and must not be relabeled as fresh in a next run.
Historical NN001/MultKAN/spline reference scores are saved separately in the
JSON; they used different training distributions and are not controlled arms.

Artifacts (relative to repository root)
Report: docs/GEOMETRY_NETWORK_TUNING.txt
Data/results/checkpoints: workflow/work/Q1_GEOMETRY_NN_REFINE/refine-01/
Selected: workflow/work/Q1_GEOMETRY_NN_REFINE/refine-01/models/{key}/checkpoint.pt
Figure: workflow/work/Q1_GEOMETRY_NN_REFINE/refine-01/comparison.png
First pass: workflow/work/Q1_GEOMETRY_NN_TUNE/tune-01/
Implementation: scripts/geometry_nn_tuning_models.py,
scripts/geometry_nn_tuning_data.py, scripts/tune_geometry_network.py,
scripts/refine_geometry_network.py.

Verification/accounting
Both accounted commands passed. A separate read-only audit found no blocking
leakage, scaling, API, or matched-test comparison issue. All 28 saved checkpoint
SHA-256 hashes were verified against freeze receipts during packaging.
Scientific subprocess time for both stages: {consumed:.6f} seconds, two CPU
threads, one worker. Project cumulative: {state['cumulative_numerical_subprocess_seconds']:.6f}/3000 seconds.
No slides, sparse baseline, old checkpoint, or earlier scientific review state
was changed. No further training was needed to package these results.
'''
    report_path=ROOT/'docs/GEOMETRY_NETWORK_TUNING.txt'
    report_path.write_text(report,encoding='utf-8')
    write(FINAL/'packaging_verification.json',dict(checkpoint_hashes_verified=verified,verification_timing='post-run packaging; not an additional training run',report_sha256=hashlib.sha256(report_path.read_bytes()).hexdigest()))
    current=state['current_geometry_network_tuning']
    current.update(status='COMPLETE_READY_FOR_REVIEW',report=str(report_path.relative_to(ROOT)),selected_architecture=selected,selected_seed=seed,
        selected_checkpoint=str((FINAL/'models'/key/'checkpoint.pt').relative_to(ROOT)),
        selected_fresh_test_scores=rows,all_final_tests_exposed=True,
        scientific_conclusion='Optimization and SiLU improve this pointwise benchmark; depth alone does not consistently help. Numerical coefficients, not a certified symbolic recovery; extrapolation remains weaker.')
    current['refinement']['status']='COMPLETE_READY_FOR_REVIEW'
    for task in ('Q1_GEOMETRY_NN_TUNE','Q1_GEOMETRY_NN_REFINE'):
        state['per_task_consumption'][task]['status']='COMPLETE_READY_FOR_REVIEW'
    write(state_path,state)
    note='''\n\n## Geometry-aware network tuning completed -- 2026-12-02\n\nThe user explicitly requested neural fine-tuning, deeper networks and improved\ntraining. Q1_GEOMETRY_NN_TUNE and Q1_GEOMETRY_NN_REFINE completed; read\ndocs/GEOMETRY_NETWORK_TUNING.txt and current_geometry_network_tuning in state.\nSeven arms with two paired seeds were trained and continued based on validation\nprogress. The validation-selected 2x32 SiLU model achieves 0.1428% response\nand 0.3181% energy-dependent coefficient error on fresh pointwise ID tests.\nLarger/deeper models did not consistently improve; lower/higher gap-scale\nresponse errors remain 4.0840%/1.2653%. This is numerical coefficient learning,\nnot exact symbolic recovery or demonstrated sparse-regression superiority.\nAll final test sets are now exposed. Preserve all checkpoints, sparse baseline,\nold failures and prior review states. No slides were changed.\n'''
    agents=ROOT/'AGENTS.md'
    if b'## Geometry-aware network tuning completed -- 2026-12-02' not in agents.read_bytes():
        with agents.open('ab') as stream:stream.write(note.encode('utf-8'))
    print(json.dumps(dict(report=str(report_path),selected=key,verified_checkpoints=len(verified),seconds=consumed),indent=2))

if __name__=='__main__':
    main()
