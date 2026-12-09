"""Controlled coefficient-network architectures and preserved frozen references.

No execution or training at import. ``create`` returns a float64 network whose
input is z=(raw-mean)/std and whose output is native C/output_scale. The caller
owns datasets, losses, optimization, validation and freeze/test chronology.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import torch
from torch import nn

from qgeom.benchmarks.q1_two_band import q1_neural_model as original
from qgeom.benchmarks.q1_two_band import q1_function_model as functional


ROOT = Path(__file__).resolve().parents[1]
NN001 = ROOT/'workflow/outbox/Q1_2B_NN001'
NN002 = ROOT/'workflow/outbox/Q1_2B_NN002'

NAMES = (
    'mlp_2x32_tanh', 'mlp_4x19_tanh', 'mlp_2x32_silu', 'mlp_2x64_tanh',
    'residual_32_2blocks', 'mlp_2x32_tomography', 'warm_mlp_2x32_tanh',
)
ALIASES = dict(baseline='mlp_2x32_tanh', deep='mlp_4x19_tanh',
               silu='mlp_2x32_silu', wide='mlp_2x64_tanh',
               residual='residual_32_2blocks', tomography='mlp_2x32_tomography',
               warm='warm_mlp_2x32_tanh')


def _read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def _hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _scales(mean, std, output_scale):
    mean, std = np.asarray(mean, dtype=float), np.asarray(std, dtype=float)
    output_scale = np.asarray(output_scale, dtype=float)
    if output_scale.ndim == 0:
        output_scale = np.full(4, float(output_scale))
    if mean.shape != (3,) or std.shape != (3,) or output_scale.shape != (4,):
        raise ValueError('Expected mean/std shape(3), output_scale scalar or shape(4)')
    if not all(np.isfinite(x).all() for x in (mean, std, output_scale)):
        raise ValueError('Nonfinite model normalization')
    if np.any(std <= 0) or np.any(output_scale <= 0):
        raise ValueError('Input and output scales must be strictly positive')
    return mean.copy(), std.copy(), output_scale.copy()


class CoefficientMLP(nn.Module):
    def __init__(self, widths=(32, 32), activation='tanh'):
        super().__init__()
        if activation not in ('tanh', 'silu'):
            raise ValueError('Unsupported activation')
        act = nn.Tanh if activation == 'tanh' else nn.SiLU
        modules = []
        previous = 3
        for width in widths:
            modules.extend((nn.Linear(previous, width), act()))
            previous = width
        modules.append(nn.Linear(previous, 4))
        self.layers = nn.Sequential(*modules)
        self.double()

    def forward(self, z):
        return self.layers(z)


class ResidualBlock(nn.Module):
    def __init__(self, width=32):
        super().__init__()
        self.first = nn.Linear(width, width)
        self.second = nn.Linear(width, width)

    def forward(self, h):
        # Fixed residual scale stabilizes two blocks without encoding an energy
        # law. Both affine matrices and both biases are trained normally.
        return torch.tanh(h+.5*self.second(torch.tanh(self.first(h))))


class ResidualCoefficientNetwork(nn.Module):
    def __init__(self, width=32, blocks=2):
        super().__init__()
        self.input = nn.Linear(3, width)
        self.blocks = nn.ModuleList(ResidualBlock(width) for _ in range(blocks))
        self.output = nn.Linear(width, 4)
        self.double()

    def forward(self, z):
        h = torch.tanh(self.input(z))
        for block in self.blocks:
            h = block(h)
        return self.output(h)


def _warm_original(mean, std, output_scale):
    """Exactly reparameterize the saved NN001 MLP into the caller's scales."""
    checkpoint = NN001/'neural_weights.npz'
    scales_path = NN001/'training_scales.json'
    scales = _read(scales_path)
    model = original.load_weights(checkpoint)
    old_mean = torch.tensor(scales['input_mean'], dtype=torch.float64)
    old_std = torch.tensor(scales['input_std'], dtype=torch.float64)
    old_conversion = torch.tensor(
        scales['target_rms']/np.asarray(scales['geometry_rms']), dtype=torch.float64)
    new_mean = torch.tensor(mean, dtype=torch.float64)
    new_std = torch.tensor(std, dtype=torch.float64)
    new_output = torch.tensor(output_scale, dtype=torch.float64)
    first, last = model.layers[0], model.layers[-1]
    if first.weight.shape != (32, 3) or last.weight.shape != (4, 32):
        raise ValueError('Saved original MLP architecture differs from expected 3-32-32-4')
    with torch.no_grad():
        old_first_weight = first.weight.detach().clone()
        # (raw-mu_old)/s_old = (s_new/s_old) z_new
        #                            +(mu_new-mu_old)/s_old.
        first.weight.mul_((new_std/old_std)[None, :])
        first.bias.add_(old_first_weight@((new_mean-old_mean)/old_std))
        # Native C = old_output * old_target_rms / old_geometry_rms.
        conversion = old_conversion/new_output
        last.weight.mul_(conversion[:, None])
        last.bias.mul_(conversion)
    model.source_provenance = dict(
        checkpoint=str(checkpoint), checkpoint_sha256=_hash(checkpoint),
        scales=str(scales_path), scales_sha256=_hash(scales_path),
        transformation='exact first/last affine reparameterization; no source coefficient teacher',
        source_input_mean=scales['input_mean'], source_input_std=scales['input_std'],
        source_output_native_conversion=old_conversion.tolist())
    return model


def create(name, seed, mean, std, output_scale):
    """Return a trainable model; forward(z_standardized) = native C/output_scale.

    The tomography arm deliberately has the SAME architecture/initialization
    as the ordinary baseline at a paired seed. Its different loss is entirely
    the caller's responsibility. Warm starts intentionally share saved weights
    across seeds; only the caller's training sample order changes with seed.
    """
    name = ALIASES.get(name, name)
    if name not in NAMES:
        raise ValueError(f'Unknown model {name!r}; expected one of {NAMES}')
    mean, std, output_scale = _scales(mean, std, output_scale)
    torch.manual_seed(int(seed))
    if name == 'warm_mlp_2x32_tanh':
        model = _warm_original(mean, std, output_scale)
    elif name == 'residual_32_2blocks':
        model = ResidualCoefficientNetwork()
    elif name == 'mlp_4x19_tanh':
        model = CoefficientMLP((19, 19, 19, 19), 'tanh')
    elif name == 'mlp_2x32_silu':
        model = CoefficientMLP((32, 32), 'silu')
    elif name == 'mlp_2x64_tanh':
        model = CoefficientMLP((64, 64), 'tanh')
    else:
        model = CoefficientMLP((32, 32), 'tanh')
    model.register_buffer('input_mean', torch.tensor(mean, dtype=torch.float64))
    model.register_buffer('input_std', torch.tensor(std, dtype=torch.float64))
    model.register_buffer('output_scale', torch.tensor(output_scale, dtype=torch.float64))
    model.architecture_name = name
    model.initialization_seed = int(seed)
    model.train()
    return model


def native_coefficients(model, raw, chunk=8192):
    """Predict native coefficients using a created model's retained scales."""
    raw = np.asarray(raw, dtype=float)
    if raw.ndim != 2 or raw.shape[1] != 3 or not np.isfinite(raw).all():
        raise ValueError('Expected finite raw spectral coordinates, shape(N,3)')
    if not len(raw):
        return np.empty((0, 4))
    was_training = model.training
    model.eval()
    pieces = []
    try:
        with torch.no_grad():
            for start in range(0, len(raw), chunk):
                x = torch.as_tensor(raw[start:start+chunk], dtype=model.input_mean.dtype,
                                    device=model.input_mean.device)
                z = (x-model.input_mean)/model.input_std
                pieces.append((model(z)*model.output_scale).detach().cpu().numpy())
    finally:
        model.train(was_training)
    return np.concatenate(pieces)


def describe(model):
    return dict(name=model.architecture_name, seed=model.initialization_seed,
                parameters=sum(p.numel() for p in model.parameters()),
                input_mean=model.input_mean.detach().cpu().tolist(),
                input_std=model.input_std.detach().cpu().tolist(),
                output_scale=model.output_scale.detach().cpu().tolist(),
                output_semantics='network output times output_scale equals native C',
                source_provenance=getattr(model, 'source_provenance', None))


class FrozenReference:
    """Read-only historical predictors; predict(raw) returns native C."""
    def __init__(self, name):
        self.name = name
        if name in ('original_mlp', 'nn001'):
            self.kind = 'original_mlp'
            weights, scales = NN001/'neural_weights.npz', NN001/'training_scales.json'
            self.model = original.load_weights(weights)
        elif name in ('multkan', 'multkan_2207'):
            self.kind = 'multkan'
            weights, scales = NN002/'multkan_2207_weights.npz', NN002/'training_scales.json'
            self.model = functional.load_network(weights)
        elif name == 'spline':
            self.kind = 'spline'
            weights, scales = NN002/'spline_weights.npz', NN002/'training_scales.json'
            with np.load(weights, allow_pickle=False) as arrays:
                self.model = arrays['weights'].copy()
        else:
            raise ValueError('Unknown frozen reference; use original_mlp, multkan_2207 or spline')
        self.scales = _read(scales)
        self.provenance = dict(name=name, weights=str(weights), weights_sha256=_hash(weights),
                               scales=str(scales), scales_sha256=_hash(scales), frozen=True)
        if isinstance(self.model, nn.Module):
            self.model.eval()
            for parameter in self.model.parameters():
                parameter.requires_grad_(False)

    def predict(self, raw):
        raw = np.asarray(raw, dtype=float)
        if raw.ndim != 2 or raw.shape[1] != 3 or not np.isfinite(raw).all():
            raise ValueError('Expected finite raw spectral coordinates, shape(N,3)')
        if not len(raw):
            return np.empty((0, 4))
        if self.kind == 'original_mlp':
            return original.original_coefficients(self.model, raw, self.scales)
        return functional.coefficients(self.model, self.kind, raw, self.scales)

    def domain_diagnostic(self, raw):
        """Expose rather than hide the historical spline/MultKAN domain limit."""
        raw = np.asarray(raw, dtype=float)
        if self.kind == 'original_mlp':
            return dict(kind=self.kind, training_range_not_encoded_in_standard_deviation=True)
        z = (raw-np.asarray(self.scales['center']))/np.asarray(self.scales['radius'])
        outside = np.abs(z) > 1
        return dict(kind=self.kind, outside_normalized_domain_fraction=float(np.mean(np.any(outside, axis=1))),
                    outside_by_coordinate=np.mean(outside, axis=0).tolist(),
                    behavior='MultKAN clips spline coordinates; spline reference extrapolates polynomial pieces')


def load_frozen(name):
    return FrozenReference(name)
