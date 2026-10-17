"""Unconstrained coefficient MLP. No inverse-gap, power library or source law."""
import numpy as np
import torch
from torch import nn


class CoefficientNetwork(nn.Module):
    """Raw spectral inputs (Delta,Sx,Sy) -> four geometric coefficients."""
    def __init__(self):
        super().__init__()
        self.layers=nn.Sequential(nn.Linear(3,32),nn.Tanh(),nn.Linear(32,32),nn.Tanh(),nn.Linear(32,4))
        self.double()

    def forward(self,z):
        return self.layers(z)


def response(coefficients,geometry):
    """No additive response intercept; gradients flow through coefficients."""
    return (coefficients*geometry).sum(dim=-1)


def training_scales(raw,geometry,labels):
    return dict(input_mean=raw.mean(axis=0).tolist(),input_std=raw.std(axis=0).tolist(),
                geometry_rms=np.sqrt(np.mean(geometry**2,axis=0)).tolist(),
                target_rms=float(np.sqrt(np.mean(labels**2))))


def original_coefficients(network,raw,scales,chunk=8192):
    values=[]
    mean=np.asarray(scales['input_mean']);std=np.asarray(scales['input_std'])
    conversion=scales['target_rms']/np.asarray(scales['geometry_rms'])
    network.eval()
    with torch.no_grad():
        for start in range(0,len(raw),chunk):
            z=torch.from_numpy(np.ascontiguousarray((raw[start:start+chunk]-mean)/std))
            values.append(network(z).numpy()*conversion)
    return np.concatenate(values)


def save_weights(path,network):
    # Numeric arrays only: loading never requires Python pickle execution.
    np.savez_compressed(path,**{k:v.detach().cpu().numpy() for k,v in network.state_dict().items()})


def load_weights(path):
    network=CoefficientNetwork()
    with np.load(path,allow_pickle=False) as arrays:
        network.load_state_dict({k:torch.from_numpy(arrays[k].copy()) for k in arrays.files})
    return network.eval()


def predict(network,raw,geometry,scales):
    """Inputs in original units; output is the reduced pointwise Kubo target."""
    return np.sum(original_coefficients(network,raw,scales)*geometry,axis=1)
