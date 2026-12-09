"""Learn a small contraction-ranking policy using synthetic graphs only.

The teacher is exact dynamic programming for a deliberately restricted grammar:
three scalar band labels, opposite-edge Q contractions, and three-edge J loops.
No response CSV, conductivity coefficient, or physical test expression is read.
Call train(out) from the accounted scientific driver, never on import.
"""
from functools import lru_cache
import json
from pathlib import Path
import random
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
DIRECTIONS = (('0', '1'), ('1', '0'), ('0', '2'), ('2', '0'), ('1', '2'), ('2', '1'))
DIRECTION_INDEX = {x: n for n, x in enumerate(DIRECTIONS)}
# Three two-edge returns and the two oriented three-edge loops.
MOVES = ((0, 1), (2, 3), (4, 5), (0, 4, 3), (2, 5, 1))


def _legal(state):
    return tuple(n for n, move in enumerate(MOVES) if all(state[j] > 0 for j in move))


def _after(state, action):
    result = list(state)
    for j in MOVES[action]:
        result[j] -= 1
    if min(result) < 0:
        raise ValueError('Illegal graph contraction')
    return tuple(result)


@lru_cache(maxsize=50000)
def _optimal(state):
    legal = _legal(state)
    if not legal:
        return sum(state)
    return min(1 + _optimal(_after(state, a)) for a in legal)


def _features(state, action):
    after = _after(state, action)
    old_moves, new_moves = _legal(state), _legal(after)
    return ([v / 4.0 for v in state] + [v / 4.0 for v in after]
            + [float(action < 3), float(action >= 3)]
            + [sum(state) / 12.0, sum(after) / 12.0,
               sum(a < 3 for a in new_moves) / 3.0,
               sum(a >= 3 for a in new_moves) / 2.0,
               sum(min(after[j] for j in move) for move in MOVES[:3]) / 6.0,
               sum(min(after[j] for j in move) for move in MOVES[3:]) / 6.0,
               sum(a < 3 for a in old_moves) / 3.0,
               sum(a >= 3 for a in old_moves) / 2.0])


def _state_from_edges(edges):
    result = [0] * 6
    for (a, b, derivative, _axis), count in edges.items():
        if not derivative and count:
            result[DIRECTION_INDEX[(str(a), str(b))]] += int(count)
    return tuple(result)


def _move_from_factor(factor):
    kind, data = factor
    if kind == 'Q':
        a, b = map(str, data[:2])
        used = frozenset((DIRECTION_INDEX[a, b], DIRECTION_INDEX[b, a]))
    elif kind == 'J':
        a, b, c = map(str, data[:3])
        used = frozenset((DIRECTION_INDEX[a, b], DIRECTION_INDEX[b, c], DIRECTION_INDEX[c, a]))
    else:
        raise ValueError('Policy can choose only Q or J contractions')
    return next(n for n, move in enumerate(MOVES) if frozenset(move) == used)


def _rollout_cost(state, choose):
    state = tuple(state)
    count = 0
    path = []
    while _legal(state):
        action = int(choose(state))
        if action not in _legal(state):
            raise AssertionError('Policy chose an illegal graph move')
        path.append(action)
        state = _after(state, action)
        count += 1
    return count + sum(state), path


def train(out: Path):
    """Return (exact-DP policy, learned policy, info), each using module's API.

    A policy is callable(candidates, remaining_edge_dict) -> selected index.
    Candidate axes do not affect this limited factor-count objective. Tensor
    placements and physics are not learned, and no full-transformer/RL claim is
    made. The MLP is supervised on optimal remaining costs, not reward-trained.
    """
    started = time.perf_counter()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        import torch
    except ModuleNotFoundError:
        sys.path[:0] = [str(ROOT/'tmp/neural_sr_deps'), str(ROOT/'tmp/pse_deps')]
        import torch
    torch.set_num_threads(2)
    torch.manual_seed(9271)
    rng = random.Random(9271)
    # Random finite directed graphs, independent of all physical expressions.
    # The balanced six-edge example is a public algebraic motif, not a CSV row.
    states = {(1, 1, 1, 1, 1, 1)}
    attempts = 0
    while len(states) < 500 and attempts < 25000:
        attempts += 1
        state = [0] * 6
        for _ in range(rng.randint(2, 8)):
            state[rng.randrange(6)] += 1
        state = tuple(state)
        if _legal(state):
            states.add(state)
    states = sorted(states)
    if len(states) != 500:
        raise AssertionError('Synthetic graph construction did not reach frozen size')
    samples = [(s, a, -(1 + _optimal(_after(s, a))))
               for s in states for a in _legal(s)]
    x = torch.tensor([_features(s, a) for s, a, _ in samples], dtype=torch.float32)
    y = torch.tensor([value / 8.0 for _, _, value in samples], dtype=torch.float32)
    width = x.shape[1]
    model = torch.nn.Sequential(torch.nn.Linear(width, 32), torch.nn.Tanh(),
                                torch.nn.Linear(32, 32), torch.nn.Tanh(),
                                torch.nn.Linear(32, 1))
    optimizer = torch.optim.Adam(model.parameters(), lr=0.012)
    training_start = time.perf_counter()
    for _ in range(150):
        optimizer.zero_grad(set_to_none=True)
        prediction = model(x).squeeze(1)
        loss = torch.mean((prediction - y) ** 2)
        loss.backward()
        optimizer.step()
    model.eval()
    training_seconds = time.perf_counter() - training_start
    with torch.no_grad():
        final_loss = float(torch.mean((model(x).squeeze(1) - y)**2))

    def dp_choose(state):
        return min(_legal(state), key=lambda a: (1 + _optimal(_after(state, a)), a))

    @lru_cache(maxsize=10000)
    def learned_scores(state):
        legal = _legal(state)
        if not legal:
            return ()
        with torch.no_grad():
            features = torch.tensor([_features(state, a) for a in legal], dtype=torch.float32)
            values = model(features).squeeze(1).tolist()
        return tuple(zip(legal, values))

    def learned_choose(state):
        return max(learned_scores(state), key=lambda item: (item[1], -item[0]))[0]

    def baseline_policy(candidates, edges):
        state = _state_from_edges(edges)
        return min(range(len(candidates)),
                   key=lambda i: (1 + _optimal(_after(state, _move_from_factor(candidates[i]))), i))

    def learned_policy(candidates, edges):
        state = _state_from_edges(edges)
        scores = dict(learned_scores(state))
        return max(range(len(candidates)),
                   key=lambda i: (scores[_move_from_factor(candidates[i])], -i))

    # Frozen model before held-out generation; every test graph is longer than
    # every training graph. No tuning or retraining follows these measurements.
    checkpoint = out/'policy.pt'
    torch.save({'state_dict': model.state_dict(), 'input_features': width,
                'architecture': [width, 32, 32, 1], 'activation': 'Tanh',
                'training_seed': 9271, 'updates': 150}, checkpoint)
    test_rng = random.Random(48391)
    heldout = set()
    while len(heldout) < 32:
        state = [0] * 6
        for _ in range(test_rng.randint(9, 12)):
            state[test_rng.randrange(6)] += 1
        state = tuple(state)
        if _legal(state):
            heldout.add(state)
    rows = []
    for state in sorted(heldout):
        pair_cost, _ = _rollout_cost(state, lambda s: _legal(s)[0])
        dp_cost, dp_path = _rollout_cost(state, dp_choose)
        learned_cost, learned_path = _rollout_cost(state, learned_choose)
        if dp_cost != _optimal(state):
            raise AssertionError('DP rollout does not attain its certified objective')
        rows.append({'edge_counts': state, 'edges': sum(state), 'pair_first_cost': pair_cost,
                     'dp_optimal_cost': dp_cost, 'learned_cost': learned_cost,
                     'dp_path': dp_path, 'learned_path': learned_path})
    motif = (1, 1, 1, 1, 1, 1)
    info = {
        'method': 'Supervised MLP scores legal Q/J contractions using exact-DP synthetic labels',
        'training_states': len(states), 'training_action_labels': len(samples),
        'training_seed': 9271, 'training_max_edges': 8,
        'updates': 150, 'hidden_layers': [32, 32], 'input_features': width,
        'final_scaled_value_mse': final_loss, 'training_seconds': training_seconds,
        'physical_csv_used_in_training': False,
        'heldout_cases': len(rows), 'heldout_seed': 48391, 'heldout_edge_range': [9, 12],
        'learned_optimal_count': sum(r['learned_cost'] == r['dp_optimal_cost'] for r in rows),
        'pair_first_optimal_count': sum(r['pair_first_cost'] == r['dp_optimal_cost'] for r in rows),
        'sum_optimal_cost': sum(r['dp_optimal_cost'] for r in rows),
        'sum_learned_cost': sum(r['learned_cost'] for r in rows),
        'sum_pair_first_cost': sum(r['pair_first_cost'] for r in rows),
        'six_edge_motif': {'pair_first_cost': _rollout_cost(motif, lambda s: _legal(s)[0])[0],
                           'dp_cost': _optimal(motif),
                           'learned_cost': _rollout_cost(motif, learned_choose)[0]},
        'checkpoint': str(checkpoint), 'teacher_cached_states': _optimal.cache_info().currsize,
        'limitations': [
            'Optimality is only for factor count within the Q/J contraction grammar.',
            'The network does not learn tensor identities, energy coefficients, or new geometric objects.',
            'It is a small supervised policy, not a reproduction of a published transformer, contrastive model, or RL method.',
            'Exact-DP baseline is likely sufficient for these small three-band graphs.',
            'Derivative edges are left untouched and add a constant residual cost.',
            'This pilot does not establish reduced training-inclusive runtime or global symbolic minimality.',
        ],
    }
    (out/'synthetic_training.json').write_text(json.dumps(
        [{'state': s, 'action': a, 'negative_optimal_remaining_cost': target}
         for s, a, target in samples], indent=2), encoding='utf-8')
    (out/'synthetic_heldout.json').write_text(json.dumps(rows, indent=2), encoding='utf-8')
    info['elapsed_seconds'] = time.perf_counter() - started
    (out/'results.json').write_text(json.dumps(info, indent=2), encoding='utf-8')
    return baseline_policy, learned_policy, info
