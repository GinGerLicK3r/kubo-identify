"""Small transformer, contrastive, and actor-critic contraction policies.

All models train only on saved synthetic graphs. Frozen models are evaluated on
longer synthetic graphs and the actual nonlinear chart by an exact rewrite
engine. These are bounded adaptations, not reproductions of published models.
No scientific execution takes place on import.
"""
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import random
import sys
import time

import geometric_simplify_policy as graph
import geometric_simplify_nonlinear as exact

ROOT = Path(__file__).resolve().parents[1]
PREVIOUS = ROOT/'workflow/work/GEOMETRIC_SIMPLIFY/compare-01'
TRAIN_SOURCE = PREVIOUS/'nonlinear_policy/synthetic_training.json'
TEST_SOURCE = PREVIOUS/'nonlinear_policy/synthetic_heldout.json'


def run(out: Path) -> dict:
    started = time.perf_counter()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        import torch
    except ModuleNotFoundError:
        sys.path[:0] = [str(ROOT/'tmp/neural_sr_deps'), str(ROOT/'tmp/pse_deps')]
        import torch
    torch.set_num_threads(2)
    training_bytes = TRAIN_SOURCE.read_bytes()
    records = json.loads(training_bytes)
    states = sorted(set(tuple(row['state']) for row in records))
    if len(states) != 500 or max(map(sum, states)) > 8:
        raise AssertionError('Saved synthetic training bank does not match frozen design')
    state_tensor = torch.tensor(states, dtype=torch.float32) / 4.0
    legal_mask = torch.zeros((len(states), 5), dtype=torch.bool)
    optimal_mask = torch.zeros_like(legal_mask)
    q_labels = []
    pair_inputs = []
    for n, state in enumerate(states):
        legal = graph._legal(state)
        costs = {a: 1 + graph._optimal(graph._after(state, a)) for a in legal}
        minimum = min(costs.values())
        for action in legal:
            legal_mask[n, action] = True
            optimal_mask[n, action] = costs[action] == minimum
            pair_inputs.append([v / 4.0 for v in state] + [float(a == action) for a in range(5)])
            q_labels.append(-costs[action] / 8.0)
    pair_tensor = torch.tensor(pair_inputs, dtype=torch.float32)
    q_tensor = torch.tensor(q_labels, dtype=torch.float32)
    methods = {}
    frozen = {}

    class TransformerScorer(torch.nn.Module):
        def __init__(self):
            super().__init__()
            self.value = torch.nn.Linear(1, 16)
            self.position = torch.nn.Parameter(torch.randn(1, 11, 16) * .03)
            layer = torch.nn.TransformerEncoderLayer(16, 2, dim_feedforward=32,
                                                      dropout=0.0, activation='gelu', batch_first=True)
            self.encoder = torch.nn.TransformerEncoder(layer, 1, enable_nested_tensor=False)
            self.head = torch.nn.Linear(16, 1)

        def forward(self, inputs):
            tokens = self.value(inputs.unsqueeze(-1)) + self.position
            return self.head(self.encoder(tokens).mean(dim=1)).squeeze(-1)

    torch.manual_seed(6121)
    transformer = TransformerScorer()
    optimizer = torch.optim.Adam(transformer.parameters(), lr=.004)
    generator = torch.Generator().manual_seed(6122)
    start = time.perf_counter()
    for _ in range(150):
        indices = torch.randint(len(pair_tensor), (96,), generator=generator)
        optimizer.zero_grad(set_to_none=True)
        loss = torch.mean((transformer(pair_tensor[indices]) - q_tensor[indices])**2)
        loss.backward()
        optimizer.step()
    transformer.eval()
    methods['transformer'] = {
        'architecture': '11 scalar tokens (6 edge counts + 5 action indicators), width16, 1 layer, 2 heads',
        'objective': 'Supervised regression to exact-DP negative remaining factor cost',
        'updates': 150, 'batch_size': 96, 'seed': 6121,
        'last_training_loss': float(loss.detach()), 'training_seconds': time.perf_counter() - start,
    }

    class ContrastiveScorer(torch.nn.Module):
        def __init__(self):
            super().__init__()
            self.state_tower = torch.nn.Sequential(torch.nn.Linear(6, 32), torch.nn.Tanh(),
                                                   torch.nn.Linear(32, 16))
            self.action_tower = torch.nn.Embedding(5, 16)

        def forward(self, inputs):
            s = torch.nn.functional.normalize(self.state_tower(inputs), dim=-1)
            a = torch.nn.functional.normalize(self.action_tower.weight, dim=-1)
            return s @ a.T / .2

    torch.manual_seed(7213)
    contrastive = ContrastiveScorer()
    optimizer = torch.optim.Adam(contrastive.parameters(), lr=.012)
    start = time.perf_counter()
    for _ in range(150):
        optimizer.zero_grad(set_to_none=True)
        scores = contrastive(state_tensor)
        # Multi-positive InfoNCE: each optimal legal action is a positive pair.
        # Nonoptimal legal contractions form the competing negative pairs.
        loss = (torch.logsumexp(scores.masked_fill(~legal_mask, -1e9), dim=1)
                - torch.logsumexp(scores.masked_fill(~optimal_mask, -1e9), dim=1)).mean()
        loss.backward()
        optimizer.step()
    contrastive.eval()
    methods['contrastive'] = {
        'architecture': 'State tower6→32→16; five learned action embeddings16; cosine similarity',
        'objective': 'Multi-positive state/action InfoNCE with exact-DP optimal actions as positives',
        'updates': 150, 'temperature': .2, 'seed': 7213,
        'last_training_loss': float(loss.detach()), 'training_seconds': time.perf_counter() - start,
        'scope': 'Contrastive action selection, not a reproduction of published term-grouping encoders',
    }

    class ActorCritic(torch.nn.Module):
        def __init__(self):
            super().__init__()
            self.trunk = torch.nn.Sequential(torch.nn.Linear(6, 32), torch.nn.Tanh())
            self.actor = torch.nn.Linear(32, 5)
            self.critic = torch.nn.Linear(32, 1)

        def forward(self, inputs):
            hidden = self.trunk(inputs)
            return self.actor(hidden), self.critic(hidden).squeeze(-1)

    torch.manual_seed(8317)
    rl = ActorCritic()
    optimizer = torch.optim.Adam(rl.parameters(), lr=.007)
    rng = random.Random(8317)
    rewards = []
    start = time.perf_counter()
    for _ in range(400):
        state = states[rng.randrange(len(states))]
        logs, values, entropies = [], [], []
        while graph._legal(state):
            inputs = torch.tensor([state], dtype=torch.float32) / 4.0
            logits, value = rl(inputs)
            mask = torch.zeros(5, dtype=torch.bool)
            mask[list(graph._legal(state))] = True
            distribution = torch.distributions.Categorical(logits=logits[0].masked_fill(~mask, -1e9))
            action = distribution.sample()
            logs.append(distribution.log_prob(action))
            values.append(value[0])
            entropies.append(distribution.entropy())
            state = graph._after(state, int(action))
        residual = sum(state)
        # A contraction costs one named factor; untouched final edges cost one each.
        returns = torch.tensor([-(len(logs) - j + residual) / 8.0 for j in range(len(logs))])
        predictions = torch.stack(values)
        advantage = returns - predictions
        loss = -(torch.stack(logs) * advantage.detach()).mean()
        loss += .5 * (advantage**2).mean() - .01 * torch.stack(entropies).mean()
        optimizer.zero_grad(set_to_none=True)
        loss.backward()
        optimizer.step()
        rewards.append(-(len(logs) + residual))
    rl.eval()
    methods['reinforcement_learning'] = {
        'architecture': 'State6→32 shared trunk, five-action actor and scalar value critic',
        'objective': 'Monte Carlo policy gradient with learned critic; reward=negative final factor count',
        'episodes': 400, 'seed': 8317, 'exact_DP_labels_used_for_training': False,
        'mean_last50_episode_reward': sum(rewards[-50:]) / 50,
        'last_training_loss': float(loss.detach()), 'training_seconds': time.perf_counter() - start,
    }

    # All checkpoints are frozen before any longer test graph or real chart is read.
    for name, model in [('transformer', transformer), ('contrastive', contrastive),
                        ('reinforcement_learning', rl)]:
        method_dir = out/name
        method_dir.mkdir(parents=True, exist_ok=True)
        torch.save({'state_dict': model.state_dict(), 'description': methods[name]}, method_dir/'checkpoint.pt')
        methods[name]['checkpoint'] = str(method_dir/'checkpoint.pt')

    @lru_cache(maxsize=10000)
    def transformer_scores(state):
        legal = graph._legal(state)
        features = [[v / 4.0 for v in state] + [float(j == a) for j in range(5)] for a in legal]
        with torch.no_grad():
            values = transformer(torch.tensor(features, dtype=torch.float32)).tolist()
        return tuple(zip(legal, values))

    @lru_cache(maxsize=10000)
    def contrastive_scores(state):
        with torch.no_grad():
            values = contrastive(torch.tensor([state], dtype=torch.float32) / 4.0)[0].tolist()
        return tuple((a, values[a]) for a in graph._legal(state))

    @lru_cache(maxsize=10000)
    def rl_scores(state):
        with torch.no_grad():
            values = rl(torch.tensor([state], dtype=torch.float32) / 4.0)[0][0].tolist()
        return tuple((a, values[a]) for a in graph._legal(state))

    frozen = {'transformer': transformer_scores, 'contrastive': contrastive_scores,
              'reinforcement_learning': rl_scores}
    testing_bytes = TEST_SOURCE.read_bytes()
    test_cases = json.loads(testing_bytes)
    test_states = [tuple(case['edge_counts']) for case in test_cases]
    if len(test_states) != 32 or min(map(sum, test_states)) <= 8:
        raise AssertionError('Saved longer held-out graph bank differs from frozen design')
    for name, scores in frozen.items():
        def choose(state, score_fn=scores):
            return max(score_fn(state), key=lambda item: (item[1], -item[0]))[0]

        results = []
        for state in test_states:
            cost, path = graph._rollout_cost(state, choose)
            optimum = graph._optimal(state)
            results.append({'state': state, 'cost': cost, 'exact_DP_cost': optimum, 'path': path})
        methods[name]['synthetic_heldout'] = {
            'cases': 32, 'optimal_count': sum(row['cost'] == row['exact_DP_cost'] for row in results),
            'total_factor_cost': sum(row['cost'] for row in results),
            'exact_DP_total_factor_cost': sum(row['exact_DP_cost'] for row in results),
            'maximum_factor_regret': max(row['cost'] - row['exact_DP_cost'] for row in results),
        }
        (out/name/'synthetic_heldout.json').write_text(json.dumps(results, indent=2), encoding='utf-8')

        def policy(candidates, edges, score_fn=scores):
            state = graph._state_from_edges(edges)
            values = dict(score_fn(state))
            return max(range(len(candidates)),
                       key=lambda i: (values[graph._move_from_factor(candidates[i])], -i))

        actual = exact.run(out/name/'nonlinear', ordering_policy=policy)
        if not actual['exact_complete_regrouping']:
            raise AssertionError('Exact physical expression equality failed')
        methods[name]['actual_nonlinear'] = actual

    baseline_path = PREVIOUS/'nonlinear/optimal_contraction_search/results.json'
    result = {
        'status': 'THREE_SMALL_ML_POLICIES_EVALUATED_WITH_EXACT_REWRITE_CHECKS',
        'training_states': len(states), 'training_max_edges': 8,
        'training_source_sha256': hashlib.sha256(training_bytes).hexdigest(),
        'heldout_source_sha256': hashlib.sha256(testing_bytes).hexdigest(),
        'all_models_frozen_before_physical_chart_evaluation': True,
        'physical_expressions_used_for_training': False,
        'methods': methods,
        'existing_exact_DP_baseline': json.loads(baseline_path.read_text(encoding='utf-8')),
        'limitations': [
            'All three models choose among the same small supplied Q/J contraction rules.',
            'This does not discover geometric identities, T/torsion definitions, energy weights, or a complete invariant basis.',
            'Contrastive learning matches graph states with useful actions; arbitrary term-grouping embeddings are not evaluated.',
            'The RL agent learns only contraction order and uses no exact-DP action labels during its updates.',
            'Tensor placements are handled by the exact engine; learned features retain only directed band-edge counts.',
            'A tiny exact-DP or triangle-first baseline can already solve this restricted cost objective.',
            'Results cannot establish superiority over published large models or training-inclusive speedup.',
        ],
    }
    result['elapsed_seconds'] = time.perf_counter() - started
    (out/'results.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
    return result
