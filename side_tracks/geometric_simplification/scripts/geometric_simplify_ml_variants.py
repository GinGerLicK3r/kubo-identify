"""Three bounded learned rewrite pilots; no execution at import.

The accounted driver calls run(out). These are small local architectures, not
replications of published systems. Legal identities are supplied and checked.
"""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import time

import numpy as np
import sympy as s
import torch
from torch import nn
from torch.nn import functional as F

import geometric_simplify_two_band as engine


ROOT = Path(__file__).resolve().parents[1]
SAVED = ROOT/'workflow/work/GEOMETRIC_SIMPLIFY/compare-01/two_band'
TRAIN_CAP_SECONDS = 8.0
Q1_VECTOR = np.array([-2., .5, .5, -.5, -.5, -.5, -.5])


class TransformerRanker(nn.Module):
    """28 semantic scalar tokens, one genuine self-attention encoder layer."""
    def __init__(self):
        super().__init__()
        self.scalar = nn.Linear(1, 16)
        self.semantic = nn.Embedding(28, 16)
        layer = nn.TransformerEncoderLayer(d_model=16, nhead=2,
                    dim_feedforward=32, dropout=0., activation='gelu', batch_first=True)
        self.encoder = nn.TransformerEncoder(layer, num_layers=1, enable_nested_tensor=False)
        self.output = nn.Linear(16, 1)

    def forward(self, x):
        positions = torch.arange(28, device=x.device)
        tokens = self.scalar(x.unsqueeze(-1))+self.semantic(positions)[None, :, :]
        return self.output(self.encoder(tokens).mean(dim=1))


class ContrastiveRanker(nn.Module):
    """Separate state/action embeddings; their normalized similarity ranks actions."""
    def __init__(self):
        super().__init__()
        self.state = nn.Sequential(nn.Linear(9, 32), nn.Tanh(), nn.Linear(32, 16))
        self.action = nn.Sequential(nn.Linear(19, 32), nn.Tanh(), nn.Linear(32, 16))

    def forward(self, x):
        state = torch.cat((x[:, :7], x[:, 24:25], x[:, 26:27]), dim=1)
        action = torch.cat((x[:, 7:24], x[:, 25:26], x[:, 27:28]), dim=1)
        z = F.normalize(self.state(state), dim=1)
        a = F.normalize(self.action(action), dim=1)
        return (z*a).sum(dim=1, keepdim=True)/.2


class ReinforceRanker(nn.Module):
    def __init__(self):
        super().__init__()
        self.policy = nn.Sequential(nn.Linear(28, 32), nn.Tanh(),
                                    nn.Linear(32, 16), nn.Tanh(), nn.Linear(16, 1))

    def forward(self, x):
        return self.policy(x)


def training_data(test_vectors):
    rng = np.random.default_rng(71937)
    prohibited = {tuple(x) for x in test_vectors} | {tuple(Q1_VECTOR)}
    records, flat_x, flat_y, raw_vectors = [], [], [], set()
    for _ in range(1400):
        target = np.zeros(9)
        ids = rng.choice(9, size=int(rng.integers(1, 3)), replace=False)
        target[ids] = rng.choice([-3, -2, -1, 1, 2, 3], size=len(ids))
        raw = target@engine.BASIS
        assert tuple(raw) not in prohibited, 'Frozen split overlaps regenerated training input'
        raw_vectors.add(tuple(raw))
        actions = engine.candidates(raw, np.zeros(9))
        if not actions:
            continue
        x = np.stack([engine.features(raw, np.zeros(9), a) for a in actions])
        y = np.array([target[a[0]] == a[1] and a[1] != 0 for a in actions], dtype=bool)
        if not y.any():
            continue
        records.append((raw, x, y))
        flat_x.extend(x)
        flat_y.extend(y)
    assert records
    return records, torch.from_numpy(np.array(flat_x)), torch.tensor(flat_y, dtype=torch.float32), raw_vectors


def _imitation_train(model, x, y):
    start = time.perf_counter()
    opt = torch.optim.Adam(model.parameters(), lr=.003)
    losses = []
    model.train()
    for _ in range(120):
        if losses and time.perf_counter()-start >= TRAIN_CAP_SECONDS:
            break
        ids = torch.randint(len(x), (64,))
        loss = F.binary_cross_entropy_with_logits(model(x[ids]).squeeze(1), y[ids])
        opt.zero_grad(); loss.backward(); opt.step()
        losses.append(float(loss.detach()))
    return dict(training_seconds=time.perf_counter()-start, optimizer_steps=len(losses),
                initial_loss=losses[0], final_loss=losses[-1], loss='binary inverse-expansion imitation',
                maximum_optimizer_steps=120, wall_cap_seconds=TRAIN_CAP_SECONDS)


def _contrastive_train(model, records):
    start = time.perf_counter()
    rng = np.random.default_rng(31012)
    opt = torch.optim.Adam(model.parameters(), lr=.003)
    losses = []
    model.train()
    for _ in range(160):
        if losses and time.perf_counter()-start >= TRAIN_CAP_SECONDS:
            break
        batch = [records[i] for i in rng.integers(len(records), size=32)]
        width = max(len(x) for _, x, _ in batch)
        features = np.zeros((len(batch), width, 28), dtype=np.float32)
        valid = np.zeros((len(batch), width), dtype=bool)
        positive = valid.copy()
        for row, (_, x, y) in enumerate(batch):
            features[row, :len(x)] = x
            valid[row, :len(x)] = True
            positive[row, :len(x)] = y
        logits = model(torch.from_numpy(features.reshape(-1, 28))).reshape(len(batch), width)
        logits = logits.masked_fill(~torch.from_numpy(valid), -1e9)
        # Multi-positive InfoNCE: inverse-expansion actions are positives;
        # other legal actions for the same state are contrastive distractors.
        positive_logits = logits.masked_fill(~torch.from_numpy(positive), -1e9)
        loss = (torch.logsumexp(logits, dim=1)-torch.logsumexp(positive_logits, dim=1)).mean()
        opt.zero_grad(); loss.backward(); opt.step()
        losses.append(float(loss.detach()))
    return dict(training_seconds=time.perf_counter()-start, optimizer_steps=len(losses),
                initial_loss=losses[0], final_loss=losses[-1], temperature=.2,
                loss='multi-positive within-state InfoNCE over normalized state/action embeddings',
                maximum_optimizer_steps=160, wall_cap_seconds=TRAIN_CAP_SECONDS)


def _reinforce_train(model, records, test_vectors):
    start = time.perf_counter()
    rng = np.random.default_rng(31013)
    opt = torch.optim.Adam(model.parameters(), lr=.003)
    prohibited = {tuple(x) for x in test_vectors} | {tuple(Q1_VECTOR)}
    rewards, losses, visited = [], [], set()
    baseline = 0.
    episodes = skipped = transitions = 0
    model.train()
    # A training budget of at most 192 sampled episodes, six legal moves each.
    for _ in range(24):
        if episodes and time.perf_counter()-start >= TRAIN_CAP_SECONDS:
            break
        batch_losses = []
        for _ in range(8):
            if episodes and time.perf_counter()-start >= TRAIN_CAP_SECONDS:
                break
            raw = records[int(rng.integers(len(records)))][0].copy()
            named = np.zeros(9)
            log_probs, entropies, step_rewards, local_visited = [], [], [], set()
            excluded = False
            for _ in range(6):
                if not np.any(raw):
                    break
                if tuple(raw) in prohibited:
                    excluded = True
                    break
                local_visited.add(tuple(raw))
                actions = engine.candidates(raw, named)
                if not actions:
                    break
                x = torch.from_numpy(np.stack([engine.features(raw, named, a) for a in actions]))
                distribution = torch.distributions.Categorical(logits=model(x).squeeze(1))
                selected = distribution.sample()
                action = actions[int(selected)]
                _, _, after, new_named = action
                reward = float(engine.cost(raw, named)-engine.cost(after, new_named))-.05
                log_probs.append(distribution.log_prob(selected))
                entropies.append(distribution.entropy())
                step_rewards.append(reward)
                raw, named = after, new_named
            episodes += 1
            if excluded:
                skipped += 1
                continue
            if not log_probs:
                continue
            visited.update(local_visited)
            transitions += len(log_probs)
            returns = []
            value = 0.
            for reward in reversed(step_rewards):
                value = reward+.95*value
                returns.append(value)
            returns.reverse()
            advantage = torch.tensor(returns, dtype=torch.float32)-baseline
            batch_losses.append(-(torch.stack(log_probs)*advantage).mean()
                                -.01*torch.stack(entropies).mean())
            total = sum(step_rewards)
            rewards.append(total)
            baseline = .95*baseline+.05*float(np.mean(returns))
        if batch_losses:
            loss = torch.stack(batch_losses).mean()
            opt.zero_grad(); loss.backward(); opt.step()
            losses.append(float(loss.detach()))
    assert not (visited & prohibited)
    return dict(training_seconds=time.perf_counter()-start, optimizer_steps=len(losses),
                sampled_episodes=episodes, transitions=transitions, skipped_for_split=skipped,
                distinct_trained_raw_states=len(visited), loss='REINFORCE with sampled categorical legal actions',
                reward='3*raw_terms+named_terms decrease minus 0.05 per move',
                discount=.95, entropy_coefficient=.01, baseline='exponential moving return mean',
                mean_episode_return=float(np.mean(rewards)) if rewards else None,
                initial_loss=losses[0] if losses else None, final_loss=losses[-1] if losses else None,
                maximum_episodes=192, maximum_moves_per_episode=6,
                wall_cap_seconds=TRAIN_CAP_SECONDS)


def _physical_problem():
    a, b, c, d, A, B, C, D = s.symbols('a b c d A B C D')
    gap, gx, gy, gxx, gxy, ex, ey, exx, exy = s.symbols(
        'Delta Delta_x Delta_y Delta_xx Delta_xy Ec_x Ec_y Ec_xx Ec_xy')
    p = s.diag(1, 0); q = s.eye(2)-p
    px = s.Matrix([[0, a], [b, 0]]); py = s.Matrix([[0, c], [d, 0]])
    pxx = s.Matrix([[-2*a*b, A], [B, 2*a*b]])
    pxy = s.Matrix([[-(a*d+b*c), C], [D, a*d+b*c]])
    jx = ex*s.eye(2)-gx*p-gap*px; jy = ey*s.eye(2)-gy*p-gap*py
    hxx = exx*s.eye(2)-gxx*p-2*gx*px-gap*pxx
    hxy = exy*s.eye(2)-gxy*p-gx*py-gy*px-gap*pxy
    qx = (p*jx*q+q*jx*p)/gap
    fp = s.trace(p*(hxx*q*jy/2+jx*qx*jy+jx*q*hxy/2))
    fp += s.trace(p*(hxy*q*jx/2+jy*qx*jx+jy*q*hxx/2))
    ff = s.trace(p*jx*q*jy)+s.trace(p*jy*q*jx)
    raw = s.expand(-fp/gap**2+2*ex*ff/gap**3)
    atoms = [a*b, a*d, b*c, A*d, B*c, a*D, b*C]
    coefficients = [raw.coeff(atom) for atom in atoms]
    assert s.expand(raw-s.Add(*[x*y for x, y in zip(coefficients, atoms)])) == 0
    symbols = s.symbols(' '.join(engine.NAMES))
    definitions = [sum(s.Rational(str(x))*m for x, m in zip(row, atoms)) for row in engine.BASIS]
    probe = {gap: 4, gx: 2, gy: 2, ex: 3, ey: 5}
    v = np.array([float(x.subs(probe)) for x in coefficients])
    assert np.array_equal(v, Q1_VECTOR)
    target = (2*ex-gx)/gap*symbols[1]-(2*ey-gy)/gap*symbols[0]-symbols[3]
    assert s.cancel(raw-target.subs(dict(zip(symbols, definitions)), simultaneous=True)) == 0
    return raw, atoms, coefficients, symbols, definitions, probe, target


def _replay_physical(problem, reduction):
    raw, atoms, coefficients, symbols, definitions, probe, target = problem
    residual = list(coefficients); named = [s.Integer(0)]*9
    for j, concrete in reduction['path']:
        row = engine.BASIS[j]
        valid = []
        for k in np.flatnonzero(row):
            coefficient = s.cancel(residual[k]/s.Rational(str(row[k])))
            if float(coefficient.subs(probe)) == concrete:
                valid.append(coefficient)
        assert valid, 'Numerical rewrite pivot has no symbolic counterpart'
        coefficient = valid[0]
        for k in range(7):
            residual[k] = s.cancel(residual[k]-coefficient*s.Rational(str(row[k])))
        named[j] += coefficient
    answer = sum(s.factor(n)*z for n, z in zip(named, symbols))+sum(c*a for c, a in zip(residual, atoms))
    back = answer.subs(dict(zip(symbols, definitions)), simultaneous=True)
    exact = s.cancel(s.expand(back-raw)) == 0
    assert exact
    return dict(formula=str(answer), exact_equality=exact,
                exact_residual='0', fully_named_symbolically=all(c == 0 for c in residual),
                symbolic_named_terms=sum(s.cancel(c) != 0 for c in named),
                target_formula=str(target),
                path=[(engine.NAMES[j], float(c)) for j, c in reduction['path']])


def _vector_certificate(v, reduction):
    # Fraction checks do not depend on floating equality or a numerical tolerance.
    for column in range(7):
        restored = Fraction(float(reduction['raw'][column]))
        restored += sum(Fraction(float(reduction['named'][j]))*
                        Fraction(float(engine.BASIS[j, column])) for j in range(9))
        assert restored == Fraction(float(v[column]))
    return True


def run(out):
    started = time.perf_counter()
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(2)
    test_payload = (SAVED/'test_raw_vectors.json').read_bytes()
    tests = np.array(json.loads(test_payload), dtype=float)
    assert tests.shape == (48, 7)
    records, x, y, train_vectors = training_data(tests)
    assert not (train_vectors & {tuple(z) for z in tests})
    models, training = {}, {}
    for name, seed, factory, architecture in (
        ('transformer', 31011, TransformerRanker, '28 semantic scalar tokens; width16; 2 heads; 1 self-attention layer'),
        ('contrastive', 31012, ContrastiveRanker, 'separate 9-32-16 state and 19-32-16 action encoders; normalized similarity'),
        ('reinforce', 31013, ReinforceRanker, '28-32-16-1 tanh policy; sampled REINFORCE training')):
        torch.manual_seed(seed)
        model = factory()
        if name == 'transformer':
            info = _imitation_train(model, x, y)
        elif name == 'contrastive':
            info = _contrastive_train(model, records)
        else:
            info = _reinforce_train(model, records, tests)
        assert info['optimizer_steps'] > 0, 'Requested method did not train'
        model.eval()
        checkpoint = out/(name+'.pt')
        torch.save(model.state_dict(), checkpoint)
        info.update(seed=seed, architecture=architecture,
                    parameters=sum(p.numel() for p in model.parameters()),
                    checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest())
        models[name] = model; training[name] = info
    freeze = dict(training=training, training_examples=len(records), training_action_pairs=len(x),
                  distinct_training_raw_vectors=len(train_vectors),
                  test_source=str(SAVED/'test_raw_vectors.json'),
                  test_source_sha256=hashlib.sha256(test_payload).hexdigest(),
                  split='same saved 48 raw vectors, disjoint from regenerated training; Q1 excluded',
                  no_test_selection=True)
    (out/'MODEL_FREEZE.json').write_text(json.dumps(freeze, indent=2), encoding='utf-8')
    # All models/checkpoints are immutable before evaluating any test outcome.
    problem = _physical_problem()
    arms = [('greedy', 'collection', None), ('beam', 'beam', None)]
    arms += [(name, 'learned', model) for name, model in models.items()]
    physical = {}
    rows = []
    for name, mode, model in arms:
        reduction = engine.reduce_vector(Q1_VECTOR, mode, model, max_depth=9)
        physical[name] = {k: reduction[k] for k in ('finished', 'seconds', 'candidates', 'named_terms', 'raw_terms')}
        physical[name].update(_replay_physical(problem, reduction))
    for index, vector in enumerate(tests):
        row = dict(case_id=index, raw_vector=vector.tolist(), methods={})
        for name, mode, model in arms:
            reduction = engine.reduce_vector(vector, mode, model, max_depth=7)
            item = {k: reduction[k] for k in ('finished', 'seconds', 'candidates', 'named_terms', 'raw_terms')}
            item['exact_fraction_certificate'] = _vector_certificate(vector, reduction)
            item['final_cost'] = 3*item['raw_terms']+item['named_terms']
            row['methods'][name] = item
        rows.append(row)
    aggregate = {}
    for name, _, _ in arms:
        values = [r['methods'][name] for r in rows]
        completed = [v for v in values if v['finished']]
        aggregate[name] = dict(cases=len(values), complete=len(completed),
            mean_named_terms_completed=float(np.mean([v['named_terms'] for v in completed])) if completed else None,
            mean_final_cost=float(np.mean([v['final_cost'] for v in values])),
            total_inference_seconds=sum(v['seconds'] for v in values),
            mean_candidates=float(np.mean([v['candidates'] for v in values])),
            exact_certificates=sum(v['exact_fraction_certificate'] for v in values))
        if name in training:
            aggregate[name]['training_plus_test_seconds'] = (
                training[name]['training_seconds']+aggregate[name]['total_inference_seconds'])
    result = dict(status='THREE_ML_PILOTS_EVALUATED', training=training, physical_Q1=physical,
                  synthetic_test=aggregate, split=freeze['split'], model_freeze_before_tests=True,
                  definitions={str(z): str(v) for z, v in zip(problem[3], problem[4])},
                  limitations=[
                      'Tiny pilots, not reproductions of published transformer, contrastive or RL systems.',
                      'All methods rank the same supplied monotone identities; no new physics identities are learned.',
                      'Transformer/contrastive use inverse-expansion supervision; REINFORCE uses sampled actions and cost rewards.',
                      'All learned rankers use the same width8 beam at evaluation; REINFORCE training uses sampled trajectories.',
                      '48 saved test vectors were historically exposed; no new prospective test or hyperparameter selection.',
                      'Three-object generators can simplify to fewer objects; no complexity-extrapolation claim.',
                      'Q1 was known beforehand but excluded from training. Exact replay proves representation equality, not discovery novelty.',
                      'Training caps are checked between updates/episodes; one in-flight operation can slightly exceed the cap.',
                      'No multiband or nonlinear transfer is established by this two-band benchmark.'])
    result['elapsed_seconds'] = time.perf_counter()-started
    (out/'test_cases.json').write_text(json.dumps(rows, indent=2), encoding='utf-8')
    (out/'training_raw_vectors.json').write_text(json.dumps(sorted(train_vectors)), encoding='utf-8')
    (out/'results.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
    return result
