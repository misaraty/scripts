from __future__ import annotations
import os

os.chdir(os.path.dirname(os.path.realpath(__file__)))
os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")

CONFIG = {
    "data_dir": "./data",
    "cache_dir": "./data/PACE_MACE_cache",
    "output_dir": "./MACE_v47",
    "mode": "train",  # train or report (regenerate figures and tables).
    "datasets": ["rmd17"],  # rmd17, 3bpa, acac
    "molecules": [  # One rMD17 model per molecule and method.
        "aspirin",
        # "ethanol",
        # "naphthalene",
        # "azobenzene",
        # "benzene",
        # "malonaldehyde",
        # "paracetamol",
        # "salicylic",
        # "toluene",
        # "uracil",
    ],
    "repeats": [
        {"split_id": 1, "seed": 42},
        # {"split_id": 1, "seed": 43},
        # {"split_id": 1, "seed": 44},
    ],
    "methods": [
        # "mace",                               # MACE
        # "mace_crossed_factors",               # MACE-CM: factor-specific channel mixing.
        # "mace_routed_shell_factors",          # MACE-PS: factor-specific partitioned-shell weights.
        # "mace_shell_slope_factors",           # MACE-GSD: factor-specific Gaussian-shell weights with center derivatives.
        "mace_ps_uniform",  # MACE-PS: uniform shell weights.
        "mace_ps_shared",  # MACE-PS: shell weights shared across factors.
        "mace_shell_uniform_no_slope",  # MACE-GSD: uniform weights, no center derivative.
        "mace_shell_factor_route_no_slope",  # MACE-GSD: factor-specific weights, no center derivative.
        "mace_shell_uniform_slope",  # MACE-GSD: uniform weights with center derivatives.
        "mace_shell_shared_route_slope",  # MACE-GSD: shared weights with center derivatives.
    ],
    "device": "cuda",  # Falls back to CPU if CUDA is unavailable.
    "dtype_rmd17": "float32",
    "dtype_molecular": "float32",
    "threads": 4,
    "epochs": 2000,
    "batch_size": 10,
    "eval_batch_size": 10,
    "eval_every": 10,  # Epochs between evaluations.
    "early_stopping_patience": 0,  # Epochs without improvement; 0 disables early stopping.
    "lr": 0.01,
    "lr_factor": 0.8,
    "scheduler_patience": 50,  # Number of plateau scheduler calls.
    "ema_decay": 0.99,
    "weight_decay": 5e-07,  # Interaction linear weights and product blocks.
    "cutoff": 5.0,  # Angstrom.
    "num_bessel": 8,
    "num_polynomial_cutoff": 5,
    "channels": 128,  # Channels per angular order.
    "hidden_lmax": 2,  # Maximum angular momentum of the hidden features.
    "max_ell": 3,  # Maximum angular momentum of edge spherical harmonics.
    "num_interactions": 2,
    "correlation": 3,
    "readout_channels": 16,
    "radial_mlp": [
        64,
        64,
        64,
    ],
    "energy_weight": 1.0,  # MSE of total molecular energies (eV).
    "force_weight": 1000.0,  # MSE of Cartesian force components (eV/Angstrom).
    "rmd17_require_official_splits": True,
    "resume": True,
    "parity_max_points": 12000,
    "dpi": 300,
    "font_families": [
        "Arial",
        "Microsoft YaHei",
        "DejaVu Sans",
    ],
    "font_size": 10,
    "font_xlabel": 11,
    "font_ylabel": 11,
    "font_xtick": 9,
    "font_ytick": 9,
    "font_legend": 9,
    "font_title": 11,
    "font_suptitle": 12,
    "font_text": 9,
    "font_panel": 12,
    "font_colorbar": 10,
    "figure_width": 7.0,  # Inches.
    "grid_alpha": 0.2,
}

import collections
import contextlib
import copy
import csv
import gc
import hashlib
import importlib.metadata
import json
import logging
import math
import platform
import random
import shutil
import sys
import tarfile
import time
import types
import warnings
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple, Type, Union
import numpy as np

try:
    import torch
    import torch.nn as nn

    _e3nn_constants = (
        torch.serialization.safe_globals([slice])
        if hasattr(torch.serialization, "safe_globals")
        else contextlib.nullcontext()
    )
    with _e3nn_constants:
        from e3nn import o3, nn as enn
        from e3nn.util.codegen import CodeGenMixin
    import opt_einsum_fx
except ImportError as exc:
    raise SystemExit(
        "Missing dependency: install e3nn, opt_einsum_fx and ase into your working CUDA PyTorch environment. "
        + str(exc)
    ) from exc
warnings.filterwarnings(
    "ignore", message=".*torch.jit.script.*deprecated.*", category=FutureWarning
)
warnings.filterwarnings(
    "ignore", message="The TorchScript type system.*", category=UserWarning
)
SCRIPT = Path(__file__).resolve()
METHOD_LABELS = {
    "mace": "MACE",
    "mace_crossed_factors": "MACE-CM",
    "mace_routed_shell_factors": "MACE-PS",
    "mace_shell_slope_factors": "MACE-GSD",
    "mace_shell_uniform_no_slope": "Uniform weights, no slope",
    "mace_shell_factor_route_no_slope": "Factor-specific routing, no slope",
    "mace_shell_uniform_slope": "Uniform weights + slope",
    "mace_shell_shared_route_slope": "Shared routing + slope",
    "mace_ps_uniform": "MACE-PS (uniform)",
    "mace_ps_shared": "MACE-PS (shared)",
}
PS_ABLATION_METHODS = ("mace_ps_uniform", "mace_ps_shared", "mace_routed_shell_factors")
MAIN_METHODS = tuple(METHOD_LABELS)
TAB_COLORS = [
    "tab:blue",
    "tab:orange",
    "tab:green",
    "tab:purple",
    "tab:red",
    "tab:brown",
    "tab:pink",
    "tab:gray",
    "tab:olive",
    "tab:cyan",
    "#003f5c",
    "#bc5090",
    "#ffa600",
]
TAB_COLORS += [
    "#668a19",
    "#335f88",
    "#945c83",
    "#735324",
    "#2c7e72",
    "#8695bd",
    "#7654a8",
    "#9a372a",
]
TAB_COLORS += ["#542788", "#b35806", "#008080", "#8c2d52", "#475f29"]
METHOD_COLORS = dict(zip(MAIN_METHODS, TAB_COLORS))
LOG = logging.getLogger(Path(CONFIG["output_dir"]).resolve().name)
LOSS_NAME = "weighted_total_mse"
LOSS_LABEL = "Weighted MSE (total E and F)"
LOSS_FORMULA = "wE*mean[dE^2] + wF*mean[dF^2]"
MACE_REFERENCE = "ACEsuit/mace v0.3.4, commit 88d49f9ed6925dec07d1777043a36e1fe4872ff3"


def scatter_sum(src, index, dim=0, dim_size=None):
    if dim < 0:
        dim += src.ndim
    if dim != 0:
        raise ValueError("This port uses scatter only along dimension zero.")
    size = (
        int(index.max()) + 1
        if dim_size is None and index.numel()
        else int(dim_size or 0)
    )
    return src.new_zeros((size, *src.shape[1:])).index_add(0, index, src)


import torch.nn.functional as F
import torch.fx

_TP = collections.namedtuple("_TP", "op, args")
_INPUT = collections.namedtuple("_INPUT", "tensor, start, stop")
ALPHABET = ["w", "x", "v", "n", "z", "r", "t", "y", "u", "o", "p", "s"]


def compute_forces(energy, positions, training=True):
    grad_outputs = [torch.ones_like(energy)]
    gradient = torch.autograd.grad(
        outputs=[energy],
        inputs=[positions],
        grad_outputs=grad_outputs,
        retain_graph=training,
        create_graph=training,
        allow_unused=True,
    )[0]
    if gradient is None:
        return torch.zeros_like(positions)
    return -1 * gradient


BATCH_EXAMPLE = 10


class MACE_BesselBasis(torch.nn.Module):
    def __init__(self, r_max: float, num_basis=8, trainable=False):
        super().__init__()
        bessel_weights = (
            np.pi
            / r_max
            * torch.linspace(
                start=1.0,
                end=num_basis,
                steps=num_basis,
                dtype=torch.get_default_dtype(),
            )
        )
        if trainable:
            self.bessel_weights = torch.nn.Parameter(bessel_weights)
        else:
            self.register_buffer("bessel_weights", bessel_weights)
        self.register_buffer(
            "r_max", torch.tensor(r_max, dtype=torch.get_default_dtype())
        )
        self.register_buffer(
            "prefactor",
            torch.tensor(np.sqrt(2.0 / r_max), dtype=torch.get_default_dtype()),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        numerator = torch.sin(self.bessel_weights * x)
        return self.prefactor * (numerator / x)

    def __repr__(self):
        return f"{self.__class__.__name__}(r_max={self.r_max}, num_basis={len(self.bessel_weights)}, trainable={self.bessel_weights.requires_grad})"


class MACE_GaussianBasis(torch.nn.Module):
    def __init__(self, r_max: float, num_basis=128, trainable=False):
        super().__init__()
        gaussian_weights = torch.linspace(
            start=0.0, end=r_max, steps=num_basis, dtype=torch.get_default_dtype()
        )
        if trainable:
            self.gaussian_weights = torch.nn.Parameter(
                gaussian_weights, requires_grad=True
            )
        else:
            self.register_buffer("gaussian_weights", gaussian_weights)
        self.coeff = -0.5 / (r_max / (num_basis - 1)) ** 2

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        x = x - self.gaussian_weights
        return torch.exp(self.coeff * torch.pow(x, 2))


class MACE_PolynomialCutoff(torch.nn.Module):
    p: torch.Tensor
    r_max: torch.Tensor

    def __init__(self, r_max: float, p=6):
        super().__init__()
        self.register_buffer("p", torch.tensor(p, dtype=torch.get_default_dtype()))
        self.register_buffer(
            "r_max", torch.tensor(r_max, dtype=torch.get_default_dtype())
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        envelope = (
            1.0
            - (self.p + 1.0) * (self.p + 2.0) / 2.0 * torch.pow(x / self.r_max, self.p)
            + self.p * (self.p + 2.0) * torch.pow(x / self.r_max, self.p + 1)
            - self.p * (self.p + 1.0) / 2 * torch.pow(x / self.r_max, self.p + 2)
        )
        return envelope * (x < self.r_max)

    def __repr__(self):
        return f"{self.__class__.__name__}(p={self.p}, r_max={self.r_max})"


def MACE_tp_out_irreps_with_instructions(
    irreps1: o3.Irreps, irreps2: o3.Irreps, target_irreps: o3.Irreps
) -> Tuple[o3.Irreps, List]:
    trainable = True
    irreps_out_list: List[Tuple[int, o3.Irreps]] = []
    instructions = []
    for i, (mul, ir_in) in enumerate(irreps1):
        for j, (_, ir_edge) in enumerate(irreps2):
            for ir_out in ir_in * ir_edge:
                if ir_out in target_irreps:
                    k = len(irreps_out_list)
                    irreps_out_list.append((mul, ir_out))
                    instructions.append((i, j, k, "uvu", trainable))
    irreps_out = o3.Irreps(irreps_out_list)
    irreps_out, permut, _ = irreps_out.sort()
    instructions = [
        (i_in1, i_in2, permut[i_out], mode, train)
        for i_in1, i_in2, i_out, mode, train in instructions
    ]
    instructions = sorted(instructions, key=lambda x: x[2])
    return (irreps_out, instructions)


def MACE_linear_out_irreps(irreps: o3.Irreps, target_irreps: o3.Irreps) -> o3.Irreps:
    irreps_mid = []
    for _, ir_in in irreps:
        found = False
        for mul, ir_out in target_irreps:
            if ir_in == ir_out:
                irreps_mid.append((mul, ir_out))
                found = True
                break
        if not found:
            raise RuntimeError(f"{ir_in} not in {target_irreps}")
    return o3.Irreps(irreps_mid)


class MACE_reshape_irreps(torch.nn.Module):
    def __init__(self, irreps: o3.Irreps) -> None:
        super().__init__()
        self.irreps = o3.Irreps(irreps)
        self.dims = []
        self.muls = []
        for mul, ir in self.irreps:
            d = ir.dim
            self.dims.append(d)
            self.muls.append(mul)

    def forward(self, tensor: torch.Tensor) -> torch.Tensor:
        ix = 0
        out = []
        batch, _ = tensor.shape
        for mul, d in zip(self.muls, self.dims):
            field = tensor[:, ix : ix + mul * d]
            ix += mul * d
            field = field.reshape(batch, mul, d)
            out.append(field)
        return torch.cat(out, dim=-1)


def MACE__wigner_nj(
    irrepss: List[o3.Irreps],
    normalization: str = "component",
    filter_ir_mid=None,
    dtype=None,
):
    irrepss = [o3.Irreps(irreps) for irreps in irrepss]
    if filter_ir_mid is not None:
        filter_ir_mid = [o3.Irrep(ir) for ir in filter_ir_mid]
    if len(irrepss) == 1:
        (irreps,) = irrepss
        ret = []
        e = torch.eye(irreps.dim, dtype=dtype)
        i = 0
        for mul, ir in irreps:
            for _ in range(mul):
                sl = slice(i, i + ir.dim)
                ret += [(ir, _INPUT(0, sl.start, sl.stop), e[sl])]
                i += ir.dim
        return ret
    *irrepss_left, irreps_right = irrepss
    ret = []
    for ir_left, path_left, C_left in MACE__wigner_nj(
        irrepss_left,
        normalization=normalization,
        filter_ir_mid=filter_ir_mid,
        dtype=dtype,
    ):
        i = 0
        for mul, ir in irreps_right:
            for ir_out in ir_left * ir:
                if filter_ir_mid is not None and ir_out not in filter_ir_mid:
                    continue
                C = o3.wigner_3j(ir_out.l, ir_left.l, ir.l, dtype=dtype)
                if normalization == "component":
                    C *= ir_out.dim**0.5
                if normalization == "norm":
                    C *= ir_left.dim**0.5 * ir.dim**0.5
                C = torch.einsum("jk,ijl->ikl", C_left.flatten(1), C)
                C = C.reshape(
                    ir_out.dim, *(irreps.dim for irreps in irrepss_left), ir.dim
                )
                for u in range(mul):
                    E = torch.zeros(
                        ir_out.dim,
                        *(irreps.dim for irreps in irrepss_left),
                        irreps_right.dim,
                        dtype=dtype,
                    )
                    sl = slice(i + u * ir.dim, i + (u + 1) * ir.dim)
                    E[..., sl] = C
                    ret += [
                        (
                            ir_out,
                            _TP(
                                op=(ir_left, ir, ir_out),
                                args=(
                                    path_left,
                                    _INPUT(len(irrepss_left), sl.start, sl.stop),
                                ),
                            ),
                            E,
                        )
                    ]
            i += mul * ir.dim
    return sorted(ret, key=lambda x: x[0])


def MACE_U_matrix_real(
    irreps_in: Union[str, o3.Irreps],
    irreps_out: Union[str, o3.Irreps],
    correlation: int,
    normalization: str = "component",
    filter_ir_mid=None,
    dtype=None,
):
    irreps_out = o3.Irreps(irreps_out)
    irrepss = [o3.Irreps(irreps_in)] * correlation
    if correlation == 4:
        filter_ir_mid = [
            (0, 1),
            (1, -1),
            (2, 1),
            (3, -1),
            (4, 1),
            (5, -1),
            (6, 1),
            (7, -1),
            (8, 1),
            (9, -1),
            (10, 1),
            (11, -1),
        ]
    wigners = MACE__wigner_nj(irrepss, normalization, filter_ir_mid, dtype)
    current_ir = wigners[0][0]
    out = []
    stack = torch.tensor([])
    for ir, _, base_o3 in wigners:
        if ir in irreps_out and ir == current_ir:
            stack = torch.cat((stack, base_o3.squeeze().unsqueeze(-1)), dim=-1)
            last_ir = current_ir
        elif ir in irreps_out and ir != current_ir:
            if len(stack) != 0:
                out += [last_ir, stack]
            stack = base_o3.squeeze().unsqueeze(-1)
            current_ir, last_ir = (ir, ir)
        else:
            current_ir = ir
    out += [last_ir, stack]
    return out


class MACE_SymmetricContraction(CodeGenMixin, torch.nn.Module):
    def __init__(
        self,
        irreps_in: o3.Irreps,
        irreps_out: o3.Irreps,
        correlation: Union[int, Dict[str, int]],
        irrep_normalization: str = "component",
        path_normalization: str = "element",
        internal_weights: Optional[bool] = None,
        shared_weights: Optional[bool] = None,
        num_elements: Optional[int] = None,
    ) -> None:
        super().__init__()
        if irrep_normalization is None:
            irrep_normalization = "component"
        if path_normalization is None:
            path_normalization = "element"
        assert irrep_normalization in ["component", "norm", "none"]
        assert path_normalization in ["element", "path", "none"]
        self.irreps_in = o3.Irreps(irreps_in)
        self.irreps_out = o3.Irreps(irreps_out)
        del irreps_in, irreps_out
        if not isinstance(correlation, tuple):
            corr = correlation
            correlation = {}
            for irrep_out in self.irreps_out:
                correlation[irrep_out] = corr
        assert shared_weights or not internal_weights
        if internal_weights is None:
            internal_weights = True
        self.internal_weights = internal_weights
        self.shared_weights = shared_weights
        del internal_weights, shared_weights
        self.contractions = torch.nn.ModuleList()
        for irrep_out in self.irreps_out:
            self.contractions.append(
                MACE_Contraction(
                    irreps_in=self.irreps_in,
                    irrep_out=o3.Irreps(str(irrep_out.ir)),
                    correlation=correlation[irrep_out],
                    internal_weights=self.internal_weights,
                    num_elements=num_elements,
                    weights=self.shared_weights,
                )
            )

    def forward(self, x: torch.Tensor, y: torch.Tensor):
        outs = [contraction(x, y) for contraction in self.contractions]
        return torch.cat(outs, dim=-1)


class MACE_Contraction(torch.nn.Module):
    def __init__(
        self,
        irreps_in: o3.Irreps,
        irrep_out: o3.Irreps,
        correlation: int,
        internal_weights: bool = True,
        num_elements: Optional[int] = None,
        weights: Optional[torch.Tensor] = None,
    ) -> None:
        super().__init__()
        self.num_features = irreps_in.count((0, 1))
        self.coupling_irreps = o3.Irreps([irrep.ir for irrep in irreps_in])
        self.correlation = correlation
        dtype = torch.get_default_dtype()
        for nu in range(1, correlation + 1):
            U_matrix = MACE_U_matrix_real(
                irreps_in=self.coupling_irreps,
                irreps_out=irrep_out,
                correlation=nu,
                dtype=dtype,
            )[-1]
            self.register_buffer(f"U_matrix_{nu}", U_matrix)
        self.contractions_weighting = torch.nn.ModuleList()
        self.contractions_features = torch.nn.ModuleList()
        self.weights = torch.nn.ParameterList([])
        for i in range(correlation, 0, -1):
            num_params = self.U_tensors(i).size()[-1]
            num_equivariance = 2 * irrep_out.lmax + 1
            num_ell = self.U_tensors(i).size()[-2]
            if i == correlation:
                parse_subscript_main = (
                    [ALPHABET[j] for j in range(i + min(irrep_out.lmax, 1) - 1)]
                    + ["ik,ekc,bci,be -> bc"]
                    + [ALPHABET[j] for j in range(i + min(irrep_out.lmax, 1) - 1)]
                )
                graph_module_main = torch.fx.symbolic_trace(
                    lambda x, y, w, z: torch.einsum(
                        "".join(parse_subscript_main), x, y, w, z
                    )
                )
                self.graph_opt_main = opt_einsum_fx.optimize_einsums_full(
                    model=graph_module_main,
                    example_inputs=(
                        torch.randn(
                            [num_equivariance] + [num_ell] * i + [num_params]
                        ).squeeze(0),
                        torch.randn((num_elements, num_params, self.num_features)),
                        torch.randn((BATCH_EXAMPLE, self.num_features, num_ell)),
                        torch.randn((BATCH_EXAMPLE, num_elements)),
                    ),
                )
                w = torch.nn.Parameter(
                    torch.randn((num_elements, num_params, self.num_features))
                    / num_params
                )
                self.weights_max = w
            else:
                parse_subscript_weighting = (
                    [ALPHABET[j] for j in range(i + min(irrep_out.lmax, 1))]
                    + ["k,ekc,be->bc"]
                    + [ALPHABET[j] for j in range(i + min(irrep_out.lmax, 1))]
                )
                parse_subscript_features = (
                    ["bc"]
                    + [ALPHABET[j] for j in range(i - 1 + min(irrep_out.lmax, 1))]
                    + ["i,bci->bc"]
                    + [ALPHABET[j] for j in range(i - 1 + min(irrep_out.lmax, 1))]
                )
                graph_module_weighting = torch.fx.symbolic_trace(
                    lambda x, y, z: torch.einsum(
                        "".join(parse_subscript_weighting), x, y, z
                    )
                )
                graph_module_features = torch.fx.symbolic_trace(
                    lambda x, y: torch.einsum("".join(parse_subscript_features), x, y)
                )
                graph_opt_weighting = opt_einsum_fx.optimize_einsums_full(
                    model=graph_module_weighting,
                    example_inputs=(
                        torch.randn(
                            [num_equivariance] + [num_ell] * i + [num_params]
                        ).squeeze(0),
                        torch.randn((num_elements, num_params, self.num_features)),
                        torch.randn((BATCH_EXAMPLE, num_elements)),
                    ),
                )
                graph_opt_features = opt_einsum_fx.optimize_einsums_full(
                    model=graph_module_features,
                    example_inputs=(
                        torch.randn(
                            [BATCH_EXAMPLE, self.num_features, num_equivariance]
                            + [num_ell] * i
                        ).squeeze(2),
                        torch.randn((BATCH_EXAMPLE, self.num_features, num_ell)),
                    ),
                )
                self.contractions_weighting.append(graph_opt_weighting)
                self.contractions_features.append(graph_opt_features)
                w = torch.nn.Parameter(
                    torch.randn((num_elements, num_params, self.num_features))
                    / num_params
                )
                self.weights.append(w)
        if not internal_weights:
            self.weights = weights[:-1]
            self.weights_max = weights[-1]

    def forward(self, x: torch.Tensor, y: torch.Tensor):
        out = self.graph_opt_main(
            self.U_tensors(self.correlation), self.weights_max, x, y
        )
        for i, (weight, contract_weights, contract_features) in enumerate(
            zip(self.weights, self.contractions_weighting, self.contractions_features)
        ):
            c_tensor = contract_weights(
                self.U_tensors(self.correlation - i - 1), weight, y
            )
            c_tensor = c_tensor + out
            out = contract_features(c_tensor, x)
        return out.reshape(out.shape[0], -1)

    def U_tensors(self, nu: int):
        return dict(self.named_buffers())[f"U_matrix_{nu}"]


class MACE_LinearNodeEmbeddingBlock(torch.nn.Module):
    def __init__(self, irreps_in: o3.Irreps, irreps_out: o3.Irreps):
        super().__init__()
        self.linear = o3.Linear(irreps_in=irreps_in, irreps_out=irreps_out)

    def forward(self, node_attrs: torch.Tensor) -> torch.Tensor:
        return self.linear(node_attrs)


class MACE_LinearReadoutBlock(torch.nn.Module):
    def __init__(self, irreps_in: o3.Irreps):
        super().__init__()
        self.linear = o3.Linear(irreps_in=irreps_in, irreps_out=o3.Irreps("0e"))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.linear(x)


class MACE_NonLinearReadoutBlock(torch.nn.Module):
    def __init__(
        self, irreps_in: o3.Irreps, MLP_irreps: o3.Irreps, gate: Optional[Callable]
    ):
        super().__init__()
        self.hidden_irreps = MLP_irreps
        self.linear_1 = o3.Linear(irreps_in=irreps_in, irreps_out=self.hidden_irreps)
        self.non_linearity = enn.Activation(irreps_in=self.hidden_irreps, acts=[gate])
        self.linear_2 = o3.Linear(
            irreps_in=self.hidden_irreps, irreps_out=o3.Irreps("0e")
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        x = self.non_linearity(self.linear_1(x))
        return self.linear_2(x)


class MACE_AtomicEnergiesBlock(torch.nn.Module):
    atomic_energies: torch.Tensor

    def __init__(self, atomic_energies: Union[np.ndarray, torch.Tensor]):
        super().__init__()
        assert len(atomic_energies.shape) == 1
        self.register_buffer(
            "atomic_energies",
            torch.tensor(atomic_energies, dtype=torch.get_default_dtype()),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return torch.matmul(x, self.atomic_energies)

    def __repr__(self):
        formatted_energies = ", ".join([f"{x:.4f}" for x in self.atomic_energies])
        return f"{self.__class__.__name__}(energies=[{formatted_energies}])"


class MACE_RadialEmbeddingBlock(torch.nn.Module):
    def __init__(
        self,
        r_max: float,
        num_bessel: int,
        num_polynomial_cutoff: int,
        radial_type: str = "bessel",
    ):
        super().__init__()
        if radial_type == "bessel":
            self.bessel_fn = MACE_BesselBasis(r_max=r_max, num_basis=num_bessel)
        elif radial_type == "gaussian":
            self.bessel_fn = MACE_GaussianBasis(r_max=r_max, num_basis=num_bessel)
        self.cutoff_fn = MACE_PolynomialCutoff(r_max=r_max, p=num_polynomial_cutoff)
        self.out_dim = num_bessel

    def forward(self, edge_lengths: torch.Tensor):
        radial = self.bessel_fn(edge_lengths)
        cutoff = self.cutoff_fn(edge_lengths)
        return radial * cutoff


class MACE_EquivariantProductBasisBlock(torch.nn.Module):
    def __init__(
        self,
        node_feats_irreps: o3.Irreps,
        target_irreps: o3.Irreps,
        correlation: int,
        use_sc: bool = True,
        num_elements: Optional[int] = None,
    ) -> None:
        super().__init__()
        self.use_sc = use_sc
        self.symmetric_contractions = MACE_SymmetricContraction(
            irreps_in=node_feats_irreps,
            irreps_out=target_irreps,
            correlation=correlation,
            num_elements=num_elements,
        )
        self.linear = o3.Linear(
            target_irreps, target_irreps, internal_weights=True, shared_weights=True
        )

    def forward(
        self,
        node_feats: torch.Tensor,
        sc: Optional[torch.Tensor],
        node_attrs: torch.Tensor,
    ) -> torch.Tensor:
        node_feats = self.symmetric_contractions(node_feats, node_attrs)
        if self.use_sc and sc is not None:
            return self.linear(node_feats) + sc
        return self.linear(node_feats)


class MACE_InteractionBlock(torch.nn.Module):
    def __init__(
        self,
        node_attrs_irreps: o3.Irreps,
        node_feats_irreps: o3.Irreps,
        edge_attrs_irreps: o3.Irreps,
        edge_feats_irreps: o3.Irreps,
        target_irreps: o3.Irreps,
        hidden_irreps: o3.Irreps,
        avg_num_neighbors: float,
        radial_MLP: Optional[List[int]] = None,
    ) -> None:
        super().__init__()
        self.node_attrs_irreps = node_attrs_irreps
        self.node_feats_irreps = node_feats_irreps
        self.edge_attrs_irreps = edge_attrs_irreps
        self.edge_feats_irreps = edge_feats_irreps
        self.target_irreps = target_irreps
        self.hidden_irreps = hidden_irreps
        self.avg_num_neighbors = avg_num_neighbors
        if radial_MLP is None:
            radial_MLP = [64, 64, 64]
        self.radial_MLP = radial_MLP
        self._setup()

    def _setup(self) -> None:
        raise NotImplementedError

    def forward(
        self,
        node_attrs: torch.Tensor,
        node_feats: torch.Tensor,
        edge_attrs: torch.Tensor,
        edge_feats: torch.Tensor,
        edge_index: torch.Tensor,
    ) -> torch.Tensor:
        raise NotImplementedError


class MACE_RealAgnosticInteractionBlock(MACE_InteractionBlock):
    def _setup(self) -> None:
        self.linear_up = o3.Linear(
            self.node_feats_irreps,
            self.node_feats_irreps,
            internal_weights=True,
            shared_weights=True,
        )
        irreps_mid, instructions = MACE_tp_out_irreps_with_instructions(
            self.node_feats_irreps, self.edge_attrs_irreps, self.target_irreps
        )
        self.conv_tp = o3.TensorProduct(
            self.node_feats_irreps,
            self.edge_attrs_irreps,
            irreps_mid,
            instructions=instructions,
            shared_weights=False,
            internal_weights=False,
        )
        input_dim = self.edge_feats_irreps.num_irreps
        self.conv_tp_weights = enn.FullyConnectedNet(
            [input_dim] + self.radial_MLP + [self.conv_tp.weight_numel],
            torch.nn.functional.silu,
        )
        irreps_mid = irreps_mid.simplify()
        self.irreps_out = self.target_irreps
        self.linear = o3.Linear(
            irreps_mid, self.irreps_out, internal_weights=True, shared_weights=True
        )
        self.skip_tp = o3.FullyConnectedTensorProduct(
            self.irreps_out, self.node_attrs_irreps, self.irreps_out
        )
        self.reshape = MACE_reshape_irreps(self.irreps_out)

    def forward(
        self,
        node_attrs: torch.Tensor,
        node_feats: torch.Tensor,
        edge_attrs: torch.Tensor,
        edge_feats: torch.Tensor,
        edge_index: torch.Tensor,
    ) -> Tuple[torch.Tensor, None]:
        sender = edge_index[0]
        receiver = edge_index[1]
        num_nodes = node_feats.shape[0]
        node_feats = self.linear_up(node_feats)
        tp_weights = self.conv_tp_weights(edge_feats)
        mji = self.conv_tp(node_feats[sender], edge_attrs, tp_weights)
        message = scatter_sum(src=mji, index=receiver, dim=0, dim_size=num_nodes)
        message = self.linear(message) / self.avg_num_neighbors
        message = self.skip_tp(message, node_attrs)
        return (self.reshape(message), None)


class MACE_RealAgnosticResidualInteractionBlock(MACE_InteractionBlock):
    def _setup(self) -> None:
        self.linear_up = o3.Linear(
            self.node_feats_irreps,
            self.node_feats_irreps,
            internal_weights=True,
            shared_weights=True,
        )
        irreps_mid, instructions = MACE_tp_out_irreps_with_instructions(
            self.node_feats_irreps, self.edge_attrs_irreps, self.target_irreps
        )
        self.conv_tp = o3.TensorProduct(
            self.node_feats_irreps,
            self.edge_attrs_irreps,
            irreps_mid,
            instructions=instructions,
            shared_weights=False,
            internal_weights=False,
        )
        input_dim = self.edge_feats_irreps.num_irreps
        self.conv_tp_weights = enn.FullyConnectedNet(
            [input_dim] + self.radial_MLP + [self.conv_tp.weight_numel],
            torch.nn.functional.silu,
        )
        irreps_mid = irreps_mid.simplify()
        self.irreps_out = self.target_irreps
        self.linear = o3.Linear(
            irreps_mid, self.irreps_out, internal_weights=True, shared_weights=True
        )
        self.skip_tp = o3.FullyConnectedTensorProduct(
            self.node_feats_irreps, self.node_attrs_irreps, self.hidden_irreps
        )
        self.reshape = MACE_reshape_irreps(self.irreps_out)

    def forward(
        self,
        node_attrs: torch.Tensor,
        node_feats: torch.Tensor,
        edge_attrs: torch.Tensor,
        edge_feats: torch.Tensor,
        edge_index: torch.Tensor,
    ) -> Tuple[torch.Tensor, torch.Tensor]:
        sender = edge_index[0]
        receiver = edge_index[1]
        num_nodes = node_feats.shape[0]
        sc = self.skip_tp(node_feats, node_attrs)
        node_feats = self.linear_up(node_feats)
        tp_weights = self.conv_tp_weights(edge_feats)
        mji = self.conv_tp(node_feats[sender], edge_attrs, tp_weights)
        message = scatter_sum(src=mji, index=receiver, dim=0, dim_size=num_nodes)
        message = self.linear(message) / self.avg_num_neighbors
        return (self.reshape(message), sc)


class MACE_ScaleShiftBlock(torch.nn.Module):
    def __init__(self, scale: float, shift: float):
        super().__init__()
        self.register_buffer(
            "scale", torch.tensor(scale, dtype=torch.get_default_dtype())
        )
        self.register_buffer(
            "shift", torch.tensor(shift, dtype=torch.get_default_dtype())
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.scale * x + self.shift

    def __repr__(self):
        scale = self.scale.detach().cpu().tolist()
        shift = self.shift.detach().cpu().tolist()
        return f"{self.__class__.__name__}(scale={scale}, shift={shift})"


def MACE_get_edge_vectors_and_lengths(
    positions: torch.Tensor,
    edge_index: torch.Tensor,
    shifts: torch.Tensor,
    normalize: bool = False,
    eps: float = 1e-09,
) -> Tuple[torch.Tensor, torch.Tensor]:
    sender = edge_index[0]
    receiver = edge_index[1]
    vectors = positions[receiver] - positions[sender] + shifts
    lengths = torch.linalg.norm(vectors, dim=-1, keepdim=True)
    if normalize:
        vectors_normed = vectors / (lengths + eps)
        return (vectors_normed, lengths)
    return (vectors, lengths)


class MACE_MACE(torch.nn.Module):
    def __init__(
        self,
        r_max: float,
        num_bessel: int,
        num_polynomial_cutoff: int,
        max_ell: int,
        interaction_cls: Type[MACE_InteractionBlock],
        interaction_cls_first: Type[MACE_InteractionBlock],
        num_interactions: int,
        num_elements: int,
        hidden_irreps: o3.Irreps,
        MLP_irreps: o3.Irreps,
        atomic_energies: np.ndarray,
        avg_num_neighbors: float,
        atomic_numbers: List[int],
        correlation: Union[int, List[int]],
        gate: Optional[Callable],
        radial_MLP: Optional[List[int]] = None,
        radial_type: Optional[str] = "bessel",
    ):
        super().__init__()
        self.register_buffer(
            "atomic_numbers", torch.tensor(atomic_numbers, dtype=torch.int64)
        )
        self.register_buffer(
            "r_max", torch.tensor(r_max, dtype=torch.get_default_dtype())
        )
        self.register_buffer(
            "num_interactions", torch.tensor(num_interactions, dtype=torch.int64)
        )
        if isinstance(correlation, int):
            correlation = [correlation] * num_interactions
        node_attr_irreps = o3.Irreps([(num_elements, (0, 1))])
        node_feats_irreps = o3.Irreps([(hidden_irreps.count(o3.Irrep(0, 1)), (0, 1))])
        self.node_embedding = MACE_LinearNodeEmbeddingBlock(
            irreps_in=node_attr_irreps, irreps_out=node_feats_irreps
        )
        self.radial_embedding = MACE_RadialEmbeddingBlock(
            r_max=r_max,
            num_bessel=num_bessel,
            num_polynomial_cutoff=num_polynomial_cutoff,
            radial_type=radial_type,
        )
        edge_feats_irreps = o3.Irreps(f"{self.radial_embedding.out_dim}x0e")
        sh_irreps = o3.Irreps.spherical_harmonics(max_ell)
        num_features = hidden_irreps.count(o3.Irrep(0, 1))
        interaction_irreps = (sh_irreps * num_features).sort()[0].simplify()
        self.spherical_harmonics = o3.SphericalHarmonics(
            sh_irreps, normalize=True, normalization="component"
        )
        if radial_MLP is None:
            radial_MLP = [64, 64, 64]
        self.atomic_energies_fn = MACE_AtomicEnergiesBlock(atomic_energies)
        inter = interaction_cls_first(
            node_attrs_irreps=node_attr_irreps,
            node_feats_irreps=node_feats_irreps,
            edge_attrs_irreps=sh_irreps,
            edge_feats_irreps=edge_feats_irreps,
            target_irreps=interaction_irreps,
            hidden_irreps=hidden_irreps,
            avg_num_neighbors=avg_num_neighbors,
            radial_MLP=radial_MLP,
        )
        self.interactions = torch.nn.ModuleList([inter])
        use_sc_first = False
        if "Residual" in str(interaction_cls_first):
            use_sc_first = True
        node_feats_irreps_out = inter.target_irreps
        prod = MACE_EquivariantProductBasisBlock(
            node_feats_irreps=node_feats_irreps_out,
            target_irreps=hidden_irreps,
            correlation=correlation[0],
            num_elements=num_elements,
            use_sc=use_sc_first,
        )
        self.products = torch.nn.ModuleList([prod])
        self.readouts = torch.nn.ModuleList()
        self.readouts.append(MACE_LinearReadoutBlock(hidden_irreps))
        for i in range(num_interactions - 1):
            if i == num_interactions - 2:
                hidden_irreps_out = str(hidden_irreps[0])
            else:
                hidden_irreps_out = hidden_irreps
            inter = interaction_cls(
                node_attrs_irreps=node_attr_irreps,
                node_feats_irreps=hidden_irreps,
                edge_attrs_irreps=sh_irreps,
                edge_feats_irreps=edge_feats_irreps,
                target_irreps=interaction_irreps,
                hidden_irreps=hidden_irreps_out,
                avg_num_neighbors=avg_num_neighbors,
                radial_MLP=radial_MLP,
            )
            self.interactions.append(inter)
            prod = MACE_EquivariantProductBasisBlock(
                node_feats_irreps=interaction_irreps,
                target_irreps=hidden_irreps_out,
                correlation=correlation[i + 1],
                num_elements=num_elements,
                use_sc=True,
            )
            self.products.append(prod)
            if i == num_interactions - 2:
                self.readouts.append(
                    MACE_NonLinearReadoutBlock(hidden_irreps_out, MLP_irreps, gate)
                )
            else:
                self.readouts.append(MACE_LinearReadoutBlock(hidden_irreps))

    def forward(
        self,
        data: Dict[str, torch.Tensor],
        training: bool = False,
        compute_force: bool = True,
        compute_virials: bool = False,
        compute_stress: bool = False,
        compute_displacement: bool = False,
    ) -> Dict[str, Optional[torch.Tensor]]:
        data["node_attrs"].requires_grad_(True)
        data["positions"].requires_grad_(True)
        num_graphs = data["ptr"].numel() - 1
        displacement = torch.zeros(
            (num_graphs, 3, 3),
            dtype=data["positions"].dtype,
            device=data["positions"].device,
        )
        if compute_virials or compute_stress or compute_displacement:
            data["positions"], data["shifts"], displacement = (
                MACE_get_symmetric_displacement(
                    positions=data["positions"],
                    unit_shifts=data["unit_shifts"],
                    cell=data["cell"],
                    edge_index=data["edge_index"],
                    num_graphs=num_graphs,
                    batch=data["batch"],
                )
            )
        node_e0 = self.atomic_energies_fn(data["node_attrs"])
        e0 = scatter_sum(src=node_e0, index=data["batch"], dim=-1, dim_size=num_graphs)
        node_feats = self.node_embedding(data["node_attrs"])
        vectors, lengths = MACE_get_edge_vectors_and_lengths(
            positions=data["positions"],
            edge_index=data["edge_index"],
            shifts=data["shifts"],
        )
        edge_attrs = self.spherical_harmonics(vectors)
        edge_feats = self.radial_embedding(lengths)
        energies = [e0]
        node_energies_list = [node_e0]
        node_feats_list = []
        for interaction, product, readout in zip(
            self.interactions, self.products, self.readouts
        ):
            node_feats, sc = interaction(
                node_attrs=data["node_attrs"],
                node_feats=node_feats,
                edge_attrs=edge_attrs,
                edge_feats=edge_feats,
                edge_index=data["edge_index"],
            )
            node_feats = product(
                node_feats=node_feats, sc=sc, node_attrs=data["node_attrs"]
            )
            node_feats_list.append(node_feats)
            node_energies = readout(node_feats).squeeze(-1)
            energy = scatter_sum(
                src=node_energies, index=data["batch"], dim=-1, dim_size=num_graphs
            )
            energies.append(energy)
            node_energies_list.append(node_energies)
        node_feats_out = torch.cat(node_feats_list, dim=-1)
        contributions = torch.stack(energies, dim=-1)
        total_energy = torch.sum(contributions, dim=-1)
        node_energy_contributions = torch.stack(node_energies_list, dim=-1)
        node_energy = torch.sum(node_energy_contributions, dim=-1)
        forces, virials, stress = MACE_get_outputs(
            energy=total_energy,
            positions=data["positions"],
            displacement=displacement,
            cell=data["cell"],
            training=training,
            compute_force=compute_force,
            compute_virials=compute_virials,
            compute_stress=compute_stress,
        )
        return {
            "energy": total_energy,
            "node_energy": node_energy,
            "contributions": contributions,
            "forces": forces,
            "virials": virials,
            "stress": stress,
            "displacement": displacement,
            "node_feats": node_feats_out,
        }


class MACE_ScaleShiftMACE(MACE_MACE):
    def __init__(self, atomic_inter_scale: float, atomic_inter_shift: float, **kwargs):
        super().__init__(**kwargs)
        self.scale_shift = MACE_ScaleShiftBlock(
            scale=atomic_inter_scale, shift=atomic_inter_shift
        )

    def forward(
        self,
        data: Dict[str, torch.Tensor],
        training: bool = False,
        compute_force: bool = True,
        compute_virials: bool = False,
        compute_stress: bool = False,
        compute_displacement: bool = False,
    ) -> Dict[str, Optional[torch.Tensor]]:
        data["positions"].requires_grad_(True)
        data["node_attrs"].requires_grad_(True)
        num_graphs = data["ptr"].numel() - 1
        displacement = torch.zeros(
            (num_graphs, 3, 3),
            dtype=data["positions"].dtype,
            device=data["positions"].device,
        )
        if compute_virials or compute_stress or compute_displacement:
            data["positions"], data["shifts"], displacement = (
                MACE_get_symmetric_displacement(
                    positions=data["positions"],
                    unit_shifts=data["unit_shifts"],
                    cell=data["cell"],
                    edge_index=data["edge_index"],
                    num_graphs=num_graphs,
                    batch=data["batch"],
                )
            )
        node_e0 = self.atomic_energies_fn(data["node_attrs"])
        e0 = scatter_sum(src=node_e0, index=data["batch"], dim=-1, dim_size=num_graphs)
        node_feats = self.node_embedding(data["node_attrs"])
        vectors, lengths = MACE_get_edge_vectors_and_lengths(
            positions=data["positions"],
            edge_index=data["edge_index"],
            shifts=data["shifts"],
        )
        edge_attrs = self.spherical_harmonics(vectors)
        edge_feats = self.radial_embedding(lengths)
        variant = getattr(self, "variant", None)
        if variant is not None:
            geometry = MolecularGeometry(
                data, vectors, lengths, self.r_max, self.covalent_radii
            )
            if hasattr(variant, "edges"):
                edge_feats, edge_attrs = variant.edges(geometry, edge_feats, edge_attrs)
            if hasattr(variant, "embedding"):
                node_feats = variant.embedding(geometry, node_feats)
        node_es_list = []
        node_feats_list = []
        for layer, (interaction, product, readout) in enumerate(
            zip(self.interactions, self.products, self.readouts)
        ):
            density, sc = interaction(
                node_attrs=data["node_attrs"],
                node_feats=node_feats,
                edge_attrs=edge_attrs,
                edge_feats=edge_feats,
                edge_index=data["edge_index"],
            )
            if hasattr(variant, "density"):
                density = variant.density(geometry, density, node_feats, layer)
            if hasattr(variant, "product"):
                node_feats = variant.product(
                    layer, product, density, sc, data["node_attrs"]
                )
            elif hasattr(variant, "geometry_product"):
                node_feats = variant.geometry_product(
                    layer, product, density, sc, data["node_attrs"], geometry
                )
            else:
                node_feats = product(
                    node_feats=density, sc=sc, node_attrs=data["node_attrs"]
                )
            node_feats_list.append(node_feats)
            node_es_list.append(readout(node_feats).squeeze(-1))
        node_feats_out = torch.cat(node_feats_list, dim=-1)
        node_inter_es = torch.sum(torch.stack(node_es_list, dim=0), dim=0)
        if hasattr(variant, "energy"):
            node_inter_es = node_inter_es + variant.energy(geometry, node_feats_list)
        node_inter_es = self.scale_shift(node_inter_es)
        inter_e = scatter_sum(
            src=node_inter_es, index=data["batch"], dim=-1, dim_size=num_graphs
        )
        total_energy = e0 + inter_e
        node_energy = node_e0 + node_inter_es
        forces, virials, stress = MACE_get_outputs(
            energy=inter_e,
            positions=data["positions"],
            displacement=displacement,
            cell=data["cell"],
            training=training,
            compute_force=compute_force,
            compute_virials=compute_virials,
            compute_stress=compute_stress,
        )
        output = {
            "energy": total_energy,
            "node_energy": node_energy,
            "interaction_energy": inter_e,
            "forces": forces,
            "virials": virials,
            "stress": stress,
            "displacement": displacement,
            "node_feats": node_feats_out,
        }
        return output


def MACE_get_outputs(
    energy,
    positions,
    displacement,
    cell,
    training=False,
    compute_force=True,
    compute_virials=False,
    compute_stress=False,
):
    if compute_virials or compute_stress:
        raise ValueError(
            "This molecular benchmark does not calculate stress or virials"
        )
    return (
        (compute_forces(energy, positions, training) if compute_force else None),
        None,
        None,
    )


def MACE_get_symmetric_displacement(**kwargs):
    raise ValueError(
        "Periodic displacement is outside this isolated-molecule benchmark"
    )


def atomic_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False))
    tmp.replace(path)


def digest(obj):
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def file_sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_table(path, rows, fields=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fields, delimiter="\t" if path.suffix == ".dat" else ","
        )
        writer.writeheader()
        writer.writerows(rows)


def write_dat(path, values, header):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(path, np.asarray(values), delimiter="\t", header=header, fmt="%.12g")


def save_torch(path, obj):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    torch.save(obj, tmp)
    tmp.replace(path)


def synchronize(device):
    if str(device).startswith("cuda"):
        torch.cuda.synchronize(device)


def seed_everything(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def setup_logger(path):
    class ScreenFilter(logging.Filter):
        def filter(self, record):
            return getattr(record, "screen", False) or record.levelno >= logging.WARNING

    class ScreenFormatter(logging.Formatter):
        def format(self, record):
            display = logging.makeLogRecord(record.__dict__)
            if hasattr(record, "screen_message"):
                display.msg, display.args = record.screen_message, ()
            return super().format(display)

    Path(path).parent.mkdir(parents=True, exist_ok=True)
    LOG.setLevel(logging.INFO)
    LOG.propagate = False
    LOG.handlers.clear()
    stream = logging.StreamHandler(sys.stdout)
    stream.addFilter(ScreenFilter())
    stream.setFormatter(ScreenFormatter("%(asctime)s %(levelname)s %(message)s"))
    file = logging.FileHandler(path, mode="a")
    file.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
    LOG.addHandler(stream)
    LOG.addHandler(file)


def package_versions():
    result = {
        "python": sys.version,
        "platform": platform.platform(),
        "torch": torch.__version__,
        "cuda_runtime": torch.version.cuda,
        "cuda_available": torch.cuda.is_available(),
    }
    for name in [
        "mace-torch",
        "e3nn",
        "ase",
        "opt_einsum_fx",
        "numpy",
        "matplotlib",
        "pandas",
    ]:
        try:
            result[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            result[name] = "not installed"
    if torch.cuda.is_available():
        result["gpu"] = torch.cuda.get_device_name(0)
        result["gpu_capability"] = list(torch.cuda.get_device_capability(0))
    return result


def safe_extract(archive, dest):
    checksum = file_sha(archive)
    marker = dest / "archive.json"
    if marker.exists():
        if json.loads(marker.read_text())["sha256"] != checksum:
            raise RuntimeError(
                "Archive changed; use another output directory: " + str(archive)
            )
        return dest
    temporary = dest.with_name(dest.name + ".partial")
    if temporary.exists():
        shutil.rmtree(temporary)
    temporary.mkdir(parents=True)
    with tarfile.open(archive, "r:*") as tar:
        for member in tar:
            target = (temporary / member.name).resolve()
            if not target.is_relative_to(temporary.resolve()):
                raise ValueError("Unsafe archive path: " + member.name)
            if member.isdir():
                target.mkdir(parents=True, exist_ok=True)
            elif member.isfile():
                target.parent.mkdir(parents=True, exist_ok=True)
                with tar.extractfile(member) as src, target.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
            else:
                raise ValueError(
                    "Archive links and special files are not supported: " + member.name
                )
    atomic_json(
        temporary / "archive.json", {"source": str(archive), "sha256": checksum}
    )
    if dest.exists():
        raise FileExistsError(dest)
    temporary.replace(dest)
    return dest


def canonical_atoms(a, require_forces=False, pace_vacuum_box=False):
    from ase import Atoms

    results = a.calc.results if a.calc is not None else {}

    def find(keys, first, second):
        for key in keys:
            if key in first:
                return first[key]
            if key in second:
                return second[key]
        return None

    energy = find(["REF_energy", "energy", "Energy", "E"], a.info, results)
    forces = find(["REF_forces", "forces", "force", "F"], a.arrays, results)
    if energy is None or not np.isfinite(float(energy)):
        raise ValueError("Missing or invalid energy label")
    known_pace_box = pace_vacuum_box and np.allclose(
        a.cell.array, np.eye(3) * 50.0, atol=1e-7
    )
    if (a.pbc.any() and not known_pace_box) or not np.isfinite(a.positions).all():
        raise ValueError("Expected finite isolated-molecule positions, pbc=False")
    if require_forces and forces is None:
        raise ValueError("Training and validation require force labels on every frame")
    b = Atoms(
        numbers=a.numbers, positions=np.array(a.positions, dtype=float), pbc=False
    )
    b.info["REF_energy"] = float(energy)
    if forces is not None:
        forces = np.asarray(forces, dtype=float)
        if forces.shape != b.positions.shape or not np.isfinite(forces).all():
            raise ValueError("Invalid force labels")
        b.arrays["REF_forces"] = forces.copy()
    for key in ["dihedrals", "dihedral_angle"]:
        if key in a.info:
            b.info[key] = a.info[key]
    return b


def read_xyz(path, require_forces=False, pace_vacuum_box=False):
    from ase.io import read

    return [
        canonical_atoms(a, require_forces, pace_vacuum_box)
        for a in read(path, index=":", format="extxyz")
    ]


def reference(frames):
    e = np.asarray([a.info["REF_energy"] for a in frames], dtype=float)
    f = np.stack(
        [a.arrays.get("REF_forces", np.full((len(a), 3), np.nan)) for a in frames]
    )
    return e, f


def coord_hash(a):
    return hashlib.sha256(
        np.asarray(a.numbers, dtype="<i4").tobytes()
        + np.round(a.positions, 8).astype("<f8").tobytes()
    ).hexdigest()


def validate_splits(train, valid, tests):
    composition = sorted(train[0].numbers.tolist())
    for group in [train, valid, *tests.values()]:
        if not group or any(sorted(a.numbers.tolist()) != composition for a in group):
            raise ValueError("Empty split or inconsistent molecular composition")
    a, b = [coord_hash(x) for x in train], [coord_hash(x) for x in valid]
    if len(set(a)) != len(a) or len(set(b)) != len(b) or set(a) & set(b):
        raise ValueError("Duplicate training/validation geometries")
    for name, frames in tests.items():
        if (set(a) | set(b)) & {coord_hash(x) for x in frames}:
            raise ValueError("Exact train/validation-test overlap: " + name)


def read_indices(path, total):
    arr = np.loadtxt(
        path, dtype=np.int64, delimiter="," if path.suffix == ".csv" else None
    ).reshape(-1)
    if (
        not len(arr)
        or len(np.unique(arr)) != len(arr)
        or arr.min() < 0
        or arr.max() >= total
    ):
        raise ValueError("Invalid zero-based official indices: " + str(path))
    return arr


def unique_file(paths, description):
    paths = sorted(set(paths))
    if len(paths) != 1:
        raise ValueError(f"Expected one {description}, found {paths}")
    return paths[0]


def find_index(root, kind, split_id):
    found = []
    for ext in ["csv", "txt"]:
        found += list(root.rglob(f"index_{kind}_{split_id:02d}.{ext}"))
    return unique_file(found, f"rMD17 {kind} indices") if found else None


def data_roots(cfg, out):
    data = Path(cfg["data_dir"]).resolve()
    if not data.exists():
        raise FileNotFoundError(
            "Create ./data beside this script and add the dataset archives."
        )
    roots = {}
    names = {
        "rmd17": "rmd17.tar.bz2",
        "3bpa": "dataset_3BPA.tar.gz",
        "acac": "dataset_acac.tar.gz",
    }
    for kind in cfg["datasets"]:
        archive = data / names[kind]
        if archive.exists():
            LOG.info("Checking/extracting %s", archive)
            roots[kind] = safe_extract(archive, Path(cfg["cache_dir"]) / kind)
        else:
            candidates = [
                data / kind,
                data / "dataset" / kind,
                data / "PACE" / "dataset" / kind,
            ]
            existing = [p for p in candidates if p.is_dir()]
            if len(existing) == 1:
                roots[kind] = existing[0]
            else:
                raise FileNotFoundError(
                    f"Missing {archive}. An extracted data/{kind}/ tree is also accepted. "
                    "rMD17 source: https://figshare.com/articles/dataset/12672038"
                )
    return roots


def molecular_paths(root):
    paths = sorted(set(root.rglob("*.xyz")) | set(root.rglob("*.extxyz")))
    train = [p for p in paths if "train" in p.stem.lower() and "300" in p.stem.lower()]
    train = unique_file(train, "300 K training-pool XYZ")
    tests = [
        p
        for p in paths
        if p != train
        and any(
            k in p.stem.lower()
            for k in ["test", "dihedral", "dih", "transfer", "rotation"]
        )
    ]
    if not tests or len(set(p.stem for p in tests)) != len(tests):
        raise ValueError("Missing or ambiguous named molecular test files")
    return train, {p.stem: p for p in tests}


def npz_rmd_frames(path):
    from ase import Atoms, units

    with np.load(path, allow_pickle=False) as raw:
        needed = ["nuclear_charges", "coords", "energies", "forces"]
        if not all(k in raw for k in needed):
            raise ValueError(
                "Expected revised MD17 NPZ keys, not original MD17: " + str(path)
            )
        z = np.asarray(raw["nuclear_charges"], dtype=int)
        r = np.asarray(raw["coords"], dtype=float)
        e = (
            np.asarray(raw["energies"], dtype=float).reshape(-1)
            * units.kcal
            / units.mol
        )
        f = np.asarray(raw["forces"], dtype=float) * units.kcal / units.mol
    if (
        r.shape != f.shape
        or r.shape != (len(e), len(z), 3)
        or not all(np.isfinite(x).all() for x in [r, e, f])
    ):
        raise ValueError("Invalid revised MD17 arrays")

    def select(ids):
        result = []
        for i in ids:
            a = Atoms(numbers=z, positions=r[i], pbc=False)
            a.info["REF_energy"] = float(e[i])
            a.arrays["REF_forces"] = f[i].copy()
            result.append(a)
        return result

    return len(e), select


def save_split(task, repeat, train, valid, tests, spec, cfg, out):
    from ase.io import write

    validate_splits(train, valid, tests)
    folder = (
        out / "splits" / task / f"split_{repeat['split_id']:02d}_seed_{repeat['seed']}"
    )
    folder.mkdir(parents=True, exist_ok=True)
    spec.update(
        task=task, repeat=repeat, units={"energy": "eV", "forces": "eV/Angstrom"}
    )
    spec["geometry_hashes"] = {
        k: [coord_hash(a) for a in v]
        for k, v in {"train": train, "valid": valid, **tests}.items()
    }
    marker = folder / "split.json"
    if marker.exists() and json.loads(marker.read_text()) != spec:
        raise RuntimeError(
            "Split settings or data changed; use a new output directory: " + str(folder)
        )
    atomic_json(marker, spec)
    paths, audits = {}, []
    for name, frames in {"train": train, "valid": valid, **tests}.items():
        if name in ["train", "valid"] and any(
            "REF_forces" not in a.arrays for a in frames
        ):
            raise ValueError("Training/validation forces are missing")
        path = folder / (name + ".xyz")
        if not path.exists():
            write(path, frames, format="extxyz")
        paths[name] = {
            "path": str(path),
            "sha256": file_sha(path),
            "frames": len(frames),
        }
        audits.append(
            {
                "task": task,
                "split": name,
                "frames": len(frames),
                "atoms": len(frames[0]),
                "force_labeled_frames": sum("REF_forces" in a.arrays for a in frames),
            }
        )
    atomic_json(folder / "files.json", paths)
    write_table(folder / "label_audit.csv", audits)
    LOG.info(
        "Prepared %s split=%s seed=%s: train=%s valid=%s tests=%s",
        task,
        repeat["split_id"],
        repeat["seed"],
        len(train),
        len(valid),
        {k: len(v) for k, v in tests.items()},
    )
    return {
        "task": task,
        **repeat,
        "folder": str(folder),
        "tests": list(tests),
        "files": paths,
    }


def prepare_jobs(cfg, out):
    roots = data_roots(cfg, out)
    jobs = []
    for kind in ["3bpa", "acac"]:
        if kind not in roots:
            continue
        path, test_paths = molecular_paths(roots[kind])
        pool = read_xyz(path, True)
        if len(pool) != 500:
            raise ValueError(
                f"{kind}: expected 500 training-pool frames, found {len(pool)}"
            )
        tests = {name: read_xyz(p) for name, p in test_paths.items()}
        for repeat in cfg["repeats"]:
            ids = np.random.default_rng(repeat["seed"]).permutation(len(pool))
            nt, nv = (450, 50)
            if len(ids) < nt + nv:
                raise ValueError("Insufficient training pool")
            tr, va = ids[:nt], ids[nt : nt + nv]
            chosen_tests = dict(tests)
            spec = {
                "split_scheme": "PACE_default_rng_450_50_from_official_300K_pool",
                "train_indices": tr.tolist(),
                "valid_indices": va.tolist(),
                "source": str(path),
                "source_sha256": file_sha(path),
                "test_sources": {
                    k: {"path": str(p), "sha256": file_sha(p)}
                    for k, p in test_paths.items()
                },
                "test_indices": {
                    k: list(range(len(v))) for k, v in chosen_tests.items()
                },
            }
            jobs.append(
                save_split(
                    kind,
                    repeat,
                    [pool[i] for i in tr],
                    [pool[i] for i in va],
                    chosen_tests,
                    spec,
                    cfg,
                    out,
                )
            )
    if "rmd17" in roots:
        root = roots["rmd17"]
        for molecule in cfg["molecules"]:
            names = (
                [molecule, "salicylic_acid"] if molecule == "salicylic" else [molecule]
            )
            files = [p for name in names for p in root.rglob(f"rmd17_{name}.npz")]
            if files:
                source = unique_file(files, molecule + " NPZ")
                total, select = npz_rmd_frames(source)
                for repeat in cfg["repeats"]:
                    ip = find_index(root, "train", repeat["split_id"])
                    it = find_index(root, "test", repeat["split_id"])
                    if ip is None or it is None:
                        if cfg["rmd17_require_official_splits"]:
                            raise FileNotFoundError(
                                f"Official rMD17 split {repeat['split_id']:02d} missing. Include splits/index_train_XX.csv and index_test_XX.csv."
                            )
                        perm = np.random.default_rng(
                            100000 + repeat["split_id"]
                        ).permutation(total)
                        budget, test_ids = perm[:1000], perm[1000:2000]
                        split_scheme = (
                            "CUSTOM_random_1000_budget_1000_test_NOT_official"
                        )
                    else:
                        budget, test_ids = (
                            read_indices(ip, total),
                            read_indices(it, total),
                        )
                        split_scheme = (
                            "official_rMD17_indices_then_PACE_default_rng_950_50"
                        )
                    if (
                        len(budget) != 1000
                        or len(test_ids) != 1000
                        or np.intersect1d(budget, test_ids).size
                    ):
                        raise ValueError(
                            "Expected disjoint official 1000/1000 rMD17 pools"
                        )
                    order = np.random.default_rng(repeat["seed"]).permutation(
                        len(budget)
                    )
                    nt, nv = (950, 50)
                    tr, va = budget[order[:nt]], budget[order[nt : nt + nv]]
                    te = test_ids
                    spec = {
                        "split_scheme": split_scheme,
                        "train_indices": tr.tolist(),
                        "valid_indices": va.tolist(),
                        "test_indices": {"test": te.tolist()},
                        "source": str(source),
                        "source_sha256": file_sha(source),
                        "source_units": "kcal/mol and kcal/mol/Angstrom",
                        "official_index_files": {"train": str(ip), "test": str(it)},
                    }
                    jobs.append(
                        save_split(
                            "rmd17_" + molecule,
                            repeat,
                            select(tr),
                            select(va),
                            {"test": select(te)},
                            spec,
                            cfg,
                            out,
                        )
                    )
            else:
                for repeat in cfg["repeats"]:
                    train_paths = [
                        p
                        for name in names
                        for p in root.rglob(
                            f"{name}/train_{repeat['split_id']:02d}.xyz"
                        )
                    ]
                    test_paths = [
                        p
                        for name in names
                        for p in root.rglob(f"{name}/test_{repeat['split_id']:02d}.xyz")
                    ]
                    source = unique_file(train_paths, molecule + " PACE train XYZ")
                    test_source = unique_file(test_paths, molecule + " PACE test XYZ")
                    pool, tests = (
                        read_xyz(source, True, pace_vacuum_box=True),
                        read_xyz(test_source, True, pace_vacuum_box=True),
                    )
                    if len(pool) != 1000 or len(tests) != 1000:
                        raise ValueError(
                            "PACE rMD17 XYZ pools must each have 1000 frames"
                        )
                    order = np.random.default_rng(repeat["seed"]).permutation(len(pool))
                    nt, nv = (950, 50)
                    tr, va = order[:nt], order[nt : nt + nv]
                    te = np.arange(len(tests))
                    spec = {
                        "split_scheme": "PACE_provided_XYZ_split_then_default_rng_950_50",
                        "train_indices": tr.tolist(),
                        "valid_indices": va.tolist(),
                        "test_indices": {"test": te.tolist()},
                        "source": str(source),
                        "source_sha256": file_sha(source),
                        "test_source": str(test_source),
                        "test_source_sha256": file_sha(test_source),
                        "source_units": "eV and eV/Angstrom (PACE preprocessed XYZ)",
                        "vacuum_box": "Released PACE 50-Angstrom boxes treated as nonperiodic, matching its original graph loader",
                    }
                    jobs.append(
                        save_split(
                            "rmd17_" + molecule,
                            repeat,
                            [pool[i] for i in tr],
                            [pool[i] for i in va],
                            {"test": [tests[i] for i in te]},
                            spec,
                            cfg,
                            out,
                        )
                    )
    if not jobs:
        raise ValueError("No selected dataset jobs")
    atomic_json(out / "jobs.json", jobs)
    return jobs


class MolecularGraphs:
    def __init__(self, frames, species, cutoff, center):
        self.frames, self.species, self.center = frames, species, float(center)
        self.graphs = []
        species_map = {z: i for i, z in enumerate(species)}
        for a in frames:
            pos = np.asarray(a.positions, dtype=np.float64)
            pos = pos - pos.mean(axis=0, keepdims=True)
            d2 = ((pos[:, None] - pos[None, :]) ** 2).sum(-1)
            sender, receiver = np.where((d2 < cutoff**2) & (d2 > 1e-16))
            if not len(sender):
                raise ValueError("Molecular graph contains no edges")
            attrs = np.eye(len(species))[[species_map[int(z)] for z in a.numbers]]
            self.graphs.append(
                (
                    pos.copy(),
                    attrs,
                    np.stack([sender, receiver]),
                    float(a.info["REF_energy"]) - self.center,
                    a.arrays.get("REF_forces", np.full_like(pos, np.nan)),
                )
            )

    def __len__(self):
        return len(self.graphs)

    def batch(self, indices, device, dtype):
        selected = [self.graphs[int(i)] for i in indices]
        counts = [len(x[0]) for x in selected]
        ptr = np.r_[0, np.cumsum(counts)]
        positions = torch.as_tensor(
            np.concatenate([x[0] for x in selected]), dtype=dtype, device=device
        )
        attrs = torch.as_tensor(
            np.concatenate([x[1] for x in selected]), dtype=dtype, device=device
        )
        edges = torch.as_tensor(
            np.concatenate([x[2] + ptr[i] for i, x in enumerate(selected)], axis=1),
            dtype=torch.long,
            device=device,
        )
        return types.SimpleNamespace(
            pos=positions,
            node_attrs=attrs,
            edge_index=edges,
            batch=torch.repeat_interleave(
                torch.arange(len(selected), device=device),
                torch.tensor(counts, device=device),
            ),
            ptr=torch.tensor(ptr, dtype=torch.long, device=device),
            y=torch.tensor([x[3] for x in selected], dtype=dtype, device=device),
            force=torch.as_tensor(
                np.concatenate([x[4] for x in selected]), dtype=dtype, device=device
            ),
        )


def training_statistics(frames, cfg):
    e, f = reference(frames)
    species = sorted(set(int(z) for a in frames for z in a.numbers))
    center = float(e.mean())
    graphs = MolecularGraphs(frames, species, cfg["cutoff"], center)
    avg = sum(x[2].shape[1] for x in graphs.graphs) / sum(len(a) for a in frames)
    sigma = float(np.sqrt(np.mean(f**2)))
    if sigma < 1e-12:
        raise ValueError("Training force scale is zero")
    return {
        "species": species,
        "energy_center_eV": center,
        "force_rms_eV_A": sigma,
        "avg_neighbors": float(avg),
    }


def score_arrays(e, f, pe, pf):
    de = np.asarray(pe, float) - e
    labeled = np.isfinite(f).all(axis=(1, 2))
    df = pf[labeled] - f[labeled]
    n = f.shape[1]
    output = {
        "E_bias_meV": float(1000 * np.mean(de)),
        "E_error_std_meV": float(1000 * np.std(de)),
        "E_MAE_meV": float(1000 * np.mean(abs(de))),
        "E_RMSE_meV": float(1000 * np.sqrt(np.mean(de**2))),
        "E_MSE_meV2": float(1e6 * np.mean(de**2)),
        "E_atom_MAE_meV": float(1000 * np.mean(abs(de)) / n),
        "E_atom_RMSE_meV": float(1000 * np.sqrt(np.mean(de**2)) / n),
        "force_labeled_frames": int(labeled.sum()),
    }
    energy_variance = float(np.sum((e - e.mean()) ** 2))
    output["E_R2"] = (
        float(1 - np.sum(de**2) / energy_variance) if energy_variance > 1e-24 else None
    )
    output.update(
        {
            "F_MAE_meV_A": float(1000 * np.mean(abs(df))),
            "F_RMSE_meV_A": float(1000 * np.sqrt(np.mean(df**2))),
            "F_MSE_meV2_A2": float(1e6 * np.mean(df**2)),
            "F_P95_meV_A": float(1000 * np.quantile(abs(df), 0.95)),
        }
        if df.size
        else {
            "F_MAE_meV_A": None,
            "F_RMSE_meV_A": None,
            "F_MSE_meV2_A2": None,
            "F_P95_meV_A": None,
        }
    )
    if df.size:
        force_variance = float(np.sum((f[labeled] - f[labeled].mean()) ** 2))
        output["F_R2"] = (
            float(1 - np.sum(df**2) / force_variance)
            if force_variance > 1e-24
            else None
        )
    else:
        output["F_R2"] = None
    return output


def predict(model, method, dataset, cfg, timings=None):
    model.eval()
    energies, forces = [], []
    dtype = getattr(torch, cfg["dtype"])
    if timings is not None:
        synchronize(cfg["device"])
        prediction_start = time.perf_counter()
        timings.update(energy_forward_seconds=0.0, force_gradient_seconds=0.0)
    with torch.enable_grad():
        for start in range(0, len(dataset), cfg["eval_batch_size"]):
            ids = np.arange(start, min(start + cfg["eval_batch_size"], len(dataset)))
            batch = dataset.batch(ids, cfg["device"], dtype)
            out = model_forward(model, method, batch, training=False, timings=timings)
            energies.append(out["energy"].detach().cpu().double().numpy())
            forces.append(out["force"].detach().cpu().double().numpy())
    if timings is not None:
        synchronize(cfg["device"])
        timings["prediction_seconds"] = time.perf_counter() - prediction_start
    return np.concatenate(energies), np.concatenate(forces).reshape(
        len(dataset), len(dataset.frames[0]), 3
    )


class ParameterEMA:
    def __init__(self, model, decay):
        self.decay = float(decay)
        self.shadow = {
            name: parameter.detach().clone()
            for name, parameter in model.named_parameters()
            if parameter.requires_grad
        }

    @torch.no_grad()
    def update(self, model):
        for name, parameter in model.named_parameters():
            if name in self.shadow:
                self.shadow[name].lerp_(parameter.detach(), 1.0 - self.decay)

    def state_dict(self):
        return {
            "decay": self.decay,
            "shadow": {
                name: value.detach().cpu().clone()
                for name, value in self.shadow.items()
            },
        }

    @torch.no_grad()
    def load_state_dict(self, state):
        if float(state["decay"]) != self.decay:
            raise RuntimeError("EMA decay differs from the resume checkpoint")
        if set(state["shadow"]) != set(self.shadow):
            raise RuntimeError("EMA parameters differ from the resume checkpoint")
        for name, target in self.shadow.items():
            source = state["shadow"][name]
            if source.shape != target.shape:
                raise RuntimeError("EMA parameter shape mismatch: " + name)
            target.copy_(source.to(device=target.device, dtype=target.dtype))

    @contextlib.contextmanager
    def average(self, model):
        backup = {}
        try:
            with torch.no_grad():
                for name, parameter in model.named_parameters():
                    if name in self.shadow:
                        backup[name] = parameter.detach().clone()
                        parameter.copy_(self.shadow[name])
            yield
        finally:
            with torch.no_grad():
                for name, parameter in model.named_parameters():
                    if name in backup:
                        parameter.copy_(backup[name])


def cpu_state(model):
    return {k: value.detach().cpu().clone() for k, value in model.state_dict().items()}


def load_best(run, cfg):
    saved = torch.load(run / "best.pt", map_location="cpu", weights_only=False)
    build_cfg = {**saved["config"], "device": cfg["device"]}
    model = make_model(saved["method"], saved["stats"], build_cfg)
    model.load_state_dict(saved["model"], strict=True)
    model.eval()
    return model, saved


def sampled_ids(size, maximum, seed=872):
    if size <= maximum:
        return np.arange(size)
    return np.sort(np.random.default_rng(seed).choice(size, maximum, replace=False))


def plot_prediction(dest, split, cfg):
    plt = plotting_setup(cfg)
    method = dest.name
    color = METHOD_COLORS[method]
    with np.load(dest / (split + ".npz"), allow_pickle=False) as result:
        e = result["energy_reference_relative_eV"] * 1000
        pe = result["energy_prediction_relative_eV"] * 1000
        f = result["forces_reference_eV_A"].reshape(-1) * 1000
        pf = result["forces_prediction_eV_A"].reshape(-1) * 1000
    frame_ids = sampled_ids(len(e), cfg["parity_max_points"])
    valid_force = np.flatnonzero(np.isfinite(f))
    force_ids = valid_force[sampled_ids(len(valid_force), cfg["parity_max_points"])]
    write_dat(
        dest / (split + "_parity_energy.dat"),
        np.column_stack([frame_ids, e[frame_ids], pe[frame_ids]]),
        "frame\tE_reference_relative_meV\tE_prediction_relative_meV",
    )
    write_dat(
        dest / (split + "_parity_force.dat"),
        np.column_stack([force_ids, f[force_ids], pf[force_ids]]),
        "flattened_component_index\tF_reference_meV_A\tF_prediction_meV_A",
    )
    fig, axes = plt.subplots(1, 2, figsize=(cfg["figure_width"], 3.2))
    for ax, x, y, unit, label in [
        (axes[0], e[frame_ids], pe[frame_ids], "meV", "Relative energy"),
        (axes[1], f[force_ids], pf[force_ids], "meV/Å", "Force component"),
    ]:
        if len(x):
            ax.scatter(
                x, y, s=5, color=color, alpha=0.4, rasterized=True, edgecolors="none"
            )
            lo, hi = min(x.min(), y.min()), max(x.max(), y.max())
            margin = max((hi - lo) * 0.04, 1e-8)
            ax.plot(
                [lo - margin, hi + margin],
                [lo - margin, hi + margin],
                color="0.3",
                lw=1,
                ls="--",
            )
            ax.set_xlim(lo - margin, hi + margin)
            ax.set_ylim(lo - margin, hi + margin)
            full_error = (
                pe - e
                if label == "Relative energy"
                else pf[valid_force] - f[valid_force]
            )
            ax.text(
                0.04,
                0.96,
                f"MAE = {np.mean(abs(full_error)):.3g}\nRMSE = {np.sqrt(np.mean(full_error**2)):.3g}",
                ha="left",
                va="top",
                transform=ax.transAxes,
                fontsize=cfg["font_size"] - 1,
            )
        else:
            ax.text(
                0.5,
                0.5,
                "No force reference labels",
                ha="center",
                transform=ax.transAxes,
            )
        ax.set_xlabel(f"Reference {label.lower()} ({unit})")
        ax.set_ylabel(f"Predicted {label.lower()} ({unit})")
        ax.set_title(METHOD_LABELS[method] + " / " + split)
        ax.grid(alpha=cfg["grid_alpha"])
    finish_figure(fig, dest / (split + "_parity"), cfg)
    fig, axes = plt.subplots(1, 2, figsize=(cfg["figure_width"], 3))
    histogram_rows = []
    for ax, errors, label in [
        (axes[0], pe - e, "Energy error (meV)"),
        (axes[1], pf[valid_force] - f[valid_force], "Force-component error (meV/Å)"),
    ]:
        if not len(errors):
            continue
        counts, edges = np.histogram(errors, bins=60)
        widths = np.diff(edges)
        density = counts / (len(errors) * widths)
        ax.bar(
            (edges[:-1] + edges[1:]) / 2, density, width=widths, color=color, alpha=0.7
        )
        for left, right, height, n in zip(edges[:-1], edges[1:], density, counts):
            histogram_rows.append(
                {
                    "quantity": label,
                    "left": left,
                    "right": right,
                    "density": height,
                    "count": int(n),
                }
            )
        ax.set_xlabel(label)
        ax.set_ylabel("Probability density")
        ax.axvline(0, color="0.3", ls="--", lw=1)
    write_table(dest / (split + "_error_histogram.dat"), histogram_rows)
    finish_figure(fig, dest / (split + "_error_histogram"), cfg)


def plot_learning(run, cfg):
    import pandas as pd

    history_path = run / "history.csv"
    if not history_path.exists():
        return
    frame = pd.read_csv(history_path)
    if frame.empty:
        return
    label = LOSS_LABEL
    figure_dir = (
        Path(cfg["output_dir"]).resolve()
        / "figure"
        / run.relative_to(Path(cfg["output_dir"]).resolve() / "runs")
    )
    figure_dir.mkdir(parents=True, exist_ok=True)
    plt = plotting_setup(cfg)
    fig, axes = plt.subplots(5, 2, figsize=(max(cfg["figure_width"] * 1.3, 9.0), 15.0))
    panels = [
        (axes[0, 0], "loss", label, True),
        (axes[1, 0], "E_MAE_meV", "Total energy MAE (meV)", False),
        (axes[1, 1], "F_MAE_meV_A", "Force MAE (meV/Å)", False),
        (axes[2, 0], "E_RMSE_meV", "Total energy RMSE (meV)", False),
        (axes[2, 1], "F_RMSE_meV_A", "Force RMSE (meV/Å)", False),
        (axes[3, 0], "E_R2", "Total energy R²", False),
        (axes[3, 1], "F_R2", "Force R²", False),
        (axes[4, 0], "E_MSE_meV2", "Total energy MSE (meV²)", False),
        (axes[4, 1], "F_MSE_meV2_A2", "Force MSE ((meV/Å)²)", False),
    ]
    for ax, metric, ylabel, log_scale in panels:
        for split, color, legend in [
            ("train", "tab:blue", "Training"),
            ("valid", "tab:orange", "Validation"),
        ]:
            key = split + "_" + metric
            data = frame.dropna(subset=[key])
            ax.plot(data.epoch, data[key], color=color, label=legend)
        ax.set_ylabel(ylabel)
        if log_scale:
            values = frame[["train_loss", "valid_loss"]].to_numpy(dtype=float)
            if np.any(np.isfinite(values)) and np.nanmin(values) > 0:
                ax.set_yscale("log")
        ax.set_xlabel("Epoch")
        ax.grid(alpha=cfg["grid_alpha"])
        ax.legend(frameon=False)
    ax = axes[0, 1]
    for key, color, label in [
        ("optimization_seconds", "tab:green", "Training optimization"),
        ("train_eval_seconds", "tab:blue", "Training-set evaluation"),
        ("valid_eval_seconds", "tab:orange", "Validation-set evaluation"),
    ]:
        data = frame.dropna(subset=[key])
        ax.plot(data.epoch, data[key], color=color, label=label)
    ax.set_xlabel("Epoch")
    ax.set_ylabel("Time per epoch / evaluation (s)")
    ax.grid(alpha=cfg["grid_alpha"])
    ax.legend(frameon=False)
    write_table(run / "learning_curves.dat", frame.to_dict("records"))
    write_table(figure_dir / "learning_curves.dat", frame.to_dict("records"))
    finish_figure(fig, figure_dir / "learning_curves", cfg)

    fig, axes = plt.subplots(2, 2, figsize=(max(cfg["figure_width"] * 1.3, 9.0), 6.5))
    for split, color, legend in [
        ("train", "tab:blue", "Training"),
        ("valid", "tab:orange", "Validation"),
    ]:
        for ax, suffix, ylabel in [
            (
                axes[0, 0],
                "eval_energy_forward_seconds",
                "Energy forward time (s)",
            ),
            (
                axes[0, 1],
                "eval_force_gradient_seconds",
                "Force gradient time (s)",
            ),
        ]:
            key = split + "_" + suffix
            data = frame.dropna(subset=[key])
            ax.plot(data.epoch, data[key], color=color, label=legend)
            ax.set_ylabel(ylabel)
        key = "cumulative_" + split + "_eval_seconds"
        axes[1, 0].plot(frame.epoch, frame[key], color=color, label=legend)
    axes[1, 0].set_ylabel("Cumulative evaluation time (s)")
    axes[1, 1].plot(
        frame.epoch,
        frame.cumulative_optimization_seconds,
        color="tab:green",
        label="Training optimization",
    )
    axes[1, 1].plot(
        frame.epoch,
        frame.elapsed_seconds,
        color="tab:purple",
        label="Training wall time",
    )
    axes[1, 1].set_ylabel("Cumulative time (s)")
    for ax in axes.flat:
        ax.set_xlabel("Epoch")
        ax.grid(alpha=cfg["grid_alpha"])
        ax.legend(frameon=False)
    time_columns = ["epoch", "task", "method", "parameters", "loss_name"] + [
        key for key in frame.columns if key.endswith("seconds")
    ]
    write_table(run / "timing_curves.dat", frame[time_columns].to_dict("records"))
    write_table(
        figure_dir / "timing_curves.dat", frame[time_columns].to_dict("records")
    )
    finish_figure(fig, figure_dir / "timing_curves", cfg)


def combined_parity(job, cfg, out):
    plt = plotting_setup(cfg)
    base = (
        out
        / "evaluation"
        / job["task"]
        / f"split_{job['split_id']:02d}_seed_{job['seed']}"
    )
    names = ["train", "valid", *job["tests"]]
    for split in names:
        fig, axes = plt.subplots(1, 2, figsize=(max(cfg["figure_width"], 9.0), 4.0))
        sources, limits = [], [[], []]
        for method in MAIN_METHODS:
            if method not in cfg["methods"]:
                continue
            prefix = base / method / split
            paths = [
                Path(str(prefix) + "_parity_energy.dat"),
                Path(str(prefix) + "_parity_force.dat"),
            ]
            for panel, path in enumerate(paths):
                if not path.exists():
                    continue
                if (
                    sum(
                        1
                        for line in path.open()
                        if line.strip() and not line.startswith("#")
                    )
                    == 0
                ):
                    continue
                data = np.loadtxt(path, ndmin=2)
                if data.size == 0:
                    continue
                axes[panel].scatter(
                    data[:, 1],
                    data[:, 2],
                    s=4,
                    alpha=0.35,
                    color=METHOD_COLORS[method],
                    label=METHOD_LABELS[method],
                    edgecolors="none",
                    rasterized=True,
                )
                limits[panel] += [float(data[:, 1:].min()), float(data[:, 1:].max())]
                sources += [
                    {
                        "quantity": "energy" if panel == 0 else "force",
                        "method": method,
                        "index": int(row[0]),
                        "reference": row[1],
                        "prediction": row[2],
                    }
                    for row in data
                ]
        for panel, ax in enumerate(axes):
            if limits[panel]:
                low, high = min(limits[panel]), max(limits[panel])
                ax.plot([low, high], [low, high], "--", color="0.3", lw=1)
            unit = "meV" if panel == 0 else "meV/Å"
            ax.set_xlabel(f"Reference ({unit})")
            ax.set_ylabel(f"Prediction ({unit})")
            ax.set_title(
                ("Relative energy" if panel == 0 else "Force components")
                + " / "
                + split
            )
            ax.grid(alpha=cfg["grid_alpha"])
        handles, labels = axes[0].get_legend_handles_labels()
        if handles:
            fig.legend(
                handles,
                labels,
                loc="upper center",
                ncol=min(5, len(labels)),
                frameon=False,
                markerscale=2,
            )
        prefix = (
            out / "figure" / job["task"] / base.name / (split + "_comparison_parity")
        )
        write_table(Path(str(prefix) + ".dat"), sources)
        finish_figure(fig, prefix, cfg)


def energy_profiles(job, cfg, out):
    if job["task"] not in ["acac", "3bpa"]:
        return
    plt = plotting_setup(cfg)
    base = (
        out
        / "evaluation"
        / job["task"]
        / f"split_{job['split_id']:02d}_seed_{job['seed']}"
    )
    for split in job["tests"]:
        if not any(
            word in split.lower()
            for word in ["dihedral", "dih", "transfer", "rotation"]
        ):
            continue
        frames = read_xyz(job["files"][split]["path"])
        x = np.arange(len(frames), dtype=float)
        coordinate = "Configuration index (released order)"
        coordinate_info = {"type": "released_order"}
        if all("dihedral_angle" in a.info for a in frames):
            x = np.asarray([float(a.info["dihedral_angle"]) for a in frames])
            coordinate = "Dihedral angle (degree)"
            coordinate_info = {"type": "released_dihedral_angle"}
        elif "transfer" in split.lower():
            oxygen = np.flatnonzero(frames[0].numbers == 8)
            hydrogen = np.flatnonzero(frames[0].numbers == 1)
            if len(oxygen) == 2 and len(hydrogen):
                distances = np.stack(
                    [
                        np.linalg.norm(
                            a.positions[hydrogen, None] - a.positions[oxygen][None],
                            axis=-1,
                        )
                        for a in frames
                    ]
                )
                proton = int(hydrogen[np.argmin(distances.sum(axis=-1).mean(axis=0))])
                x = np.asarray(
                    [
                        np.linalg.norm(a.positions[proton] - a.positions[oxygen[0]])
                        - np.linalg.norm(a.positions[proton] - a.positions[oxygen[1]])
                        for a in frames
                    ]
                )
                coordinate = "Proton-transfer coordinate, d(O1,H)-d(O2,H) (Å)"
                coordinate_info = {
                    "type": "distance_difference",
                    "zero_based_oxygen_indices": oxygen.tolist(),
                    "zero_based_hydrogen_index": proton,
                }
        rows, reference_energy = [], None
        fig, ax = plt.subplots(figsize=(cfg["figure_width"], 3.5))
        order = np.argsort(x)
        for method in MAIN_METHODS:
            if method not in cfg["methods"]:
                continue
            with np.load(base / method / (split + ".npz"), allow_pickle=False) as p:
                ref = p["energy_reference_relative_eV"] * 1000
                pred = p["energy_prediction_relative_eV"] * 1000
            if reference_energy is None:
                reference_energy = ref
                ax.plot(
                    x[order],
                    ref[order],
                    color="black",
                    lw=1.8,
                    ls="--",
                    label="Reference",
                )
            ax.plot(
                x[order],
                pred[order],
                color=METHOD_COLORS[method],
                lw=1.2,
                label=METHOD_LABELS[method],
            )
            rows += [
                {
                    "frame": i,
                    "coordinate": xx,
                    "method": method,
                    "reference_relative_meV": rr,
                    "prediction_relative_meV": pp,
                }
                for i, (xx, rr, pp) in enumerate(zip(x, ref, pred))
            ]
        ax.set_xlabel(coordinate)
        ax.set_ylabel("Energy relative to training mean (meV)")
        handles, labels = ax.get_legend_handles_labels()
        fig.legend(
            handles, labels, loc="upper center", ncol=min(5, len(labels)), frameon=False
        )
        ax.grid(alpha=cfg["grid_alpha"])
        prefix = out / "figure" / job["task"] / base.name / (split + "_energy_profile")
        write_table(Path(str(prefix) + ".dat"), rows)
        atomic_json(Path(str(prefix) + "_coordinate.json"), coordinate_info)
        finish_figure(fig, prefix, cfg)


def summarize(cfg, out):
    import pandas as pd

    paths = sorted((out / "evaluation").glob("*/*/*/metrics.csv"))
    if not paths:
        return
    plt = plotting_setup(cfg)
    results = pd.concat([pd.read_csv(p) for p in paths], ignore_index=True)
    results = results[results.method.isin(cfg["methods"])]
    for suffix in (".csv", ".dat"):
        write_table(
            out / "table" / ("all_metrics" + suffix), results.to_dict("records")
        )
    metrics = [
        "E_MAE_meV",
        "E_RMSE_meV",
        "F_MAE_meV_A",
        "F_RMSE_meV_A",
        "E_R2",
        "F_R2",
        "E_MSE_meV2",
        "F_MSE_meV2_A2",
    ]
    summary = results.groupby(["task", "split", "method"])[metrics].agg(
        ["mean", "std", "count"]
    )
    summary.columns = ["_".join(c) for c in summary.columns]
    summary = summary.reset_index()
    for suffix in (".csv", ".dat"):
        write_table(
            out / "table" / ("summary_mean_std" + suffix), summary.to_dict("records")
        )
    timings = sorted((out / "evaluation").glob("*/*/*/timing.json"))
    timing = pd.DataFrame([json.loads(p.read_text()) for p in timings])
    if len(timing):
        timing = timing[timing.method.isin(cfg["methods"])]
        for suffix in (".csv", ".dat"):
            write_table(out / "table" / ("timing" + suffix), timing.to_dict("records"))
    tests = results[~results.split.isin(["train", "valid"])]
    paired = []
    for baseline in [m for m in ("mace",) if m in cfg["methods"]]:
        for candidate in [m for m in cfg["methods"] if m in VARIANT_SPECS]:
            for metric in metrics[:4]:
                wide = tests.pivot_table(
                    index=["task", "split", "split_id", "seed"],
                    columns="method",
                    values=metric,
                )
                if baseline not in wide or candidate not in wide:
                    continue
                joined = wide[[baseline, candidate]].dropna()
                for (task, split), block in joined.groupby(level=["task", "split"]):
                    delta = (block[baseline] - block[candidate]).to_numpy()
                    gain = 100 * delta / np.maximum(block[baseline].to_numpy(), 1e-12)
                    low = high = np.nan
                    if len(delta) >= 2:
                        rng = np.random.default_rng(42)
                        samples = np.mean(
                            delta[rng.integers(len(delta), size=(10000, len(delta)))],
                            axis=1,
                        )
                        low, high = np.quantile(samples, [0.025, 0.975])
                    paired.append(
                        {
                            "task": task,
                            "split": split,
                            "metric": metric,
                            "baseline": baseline,
                            "candidate": candidate,
                            "n_paired_repeats": len(delta),
                            "mean_baseline_minus_candidate": float(delta.mean()),
                            "mean_improvement_percent": float(gain.mean()),
                            "paired_bootstrap_low": low,
                            "paired_bootstrap_high": high,
                            "uncertainty_unit": "paired_split_seed_repeat",
                        }
                    )
    if paired:
        for suffix in (".csv", ".dat"):
            write_table(out / "table" / ("paired_improvements" + suffix), paired)
    test_summary = summary[~summary.split.isin(["train", "valid"])]
    for task, block in test_summary.groupby("task"):
        methods = [m for m in cfg["methods"] if m in set(block.method)]
        splits = list(dict.fromkeys(block.split))
        fig, axes = plt.subplots(1, 2, figsize=(max(cfg["figure_width"], 9.0), 4.0))
        rows = []
        width = 0.8 / max(len(methods), 1)
        for panel, metric in enumerate(primary_metrics(task)):
            for i, method in enumerate(methods):
                y, err = [], []
                for split in splits:
                    selected = block[(block.method == method) & (block.split == split)]
                    mean = (
                        float(selected[metric + "_mean"].iloc[0])
                        if len(selected)
                        else np.nan
                    )
                    std = (
                        float(selected[metric + "_std"].iloc[0])
                        if len(selected)
                        else np.nan
                    )
                    y.append(mean)
                    err.append(std if np.isfinite(std) else 0.0)
                    rows.append(
                        {
                            "method": method,
                            "split": split,
                            "metric": metric,
                            "mean": mean,
                            "std": std,
                        }
                    )
                x = np.arange(len(splits)) + (i - (len(methods) - 1) / 2) * width
                axes[panel].bar(
                    x,
                    y,
                    yerr=err,
                    width=width * 0.94,
                    capsize=1.5,
                    label=METHOD_LABELS[method],
                    color=METHOD_COLORS[method],
                )
            axes[panel].set_xticks(
                np.arange(len(splits)), splits, rotation=25, ha="right"
            )
            metric_name = "MAE" if task.startswith("rmd17_") else "RMSE"
            axes[panel].set_ylabel(
                ("Energy " + metric_name + " (meV)")
                if panel == 0
                else ("Force " + metric_name + " (meV/Angstrom)")
            )
            axes[panel].grid(axis="y", alpha=cfg["grid_alpha"])
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(
            handles, labels, loc="upper center", ncol=min(5, len(labels)), frameon=False
        )
        prefix = out / "figure" / (task + "_test_" + metric_name)
        write_table(Path(str(prefix) + ".dat"), rows)
        finish_figure(fig, prefix, cfg)
    if len(timing):
        for task, block in timing.groupby("task"):
            methods = [m for m in cfg["methods"] if m in set(block.method)]
            for quantity, label in [
                ("train_seconds", "Training time (s)"),
                (
                    "prediction_ms_per_structure",
                    "Validation prediction time (ms/structure)",
                ),
                ("parameters", "Model parameters"),
            ]:
                grouped = (
                    block.groupby("method")[quantity]
                    .agg(["mean", "std", "count"])
                    .reindex(methods)
                )
                fig, ax = plt.subplots(figsize=(max(6.0, len(methods) * 0.8), 3.8))
                ax.bar(
                    np.arange(len(methods)),
                    grouped["mean"],
                    yerr=grouped["std"].fillna(0),
                    color=[METHOD_COLORS[m] for m in methods],
                    capsize=2,
                )
                ax.set_xticks(
                    np.arange(len(methods)),
                    [METHOD_LABELS[m] for m in methods],
                    rotation=35,
                    ha="right",
                )
                ax.set_ylabel(label)
                ax.set_title(task)
                ax.grid(axis="y", alpha=cfg["grid_alpha"])
                prefix = out / "figure" / (task + "_" + quantity)
                write_table(
                    Path(str(prefix) + ".dat"), grouped.reset_index().to_dict("records")
                )
                finish_figure(fig, prefix, cfg)
    accuracy_speed_table(cfg, out)
    LOG.info("Metrics summarized in %s", out / "table")


def publication_tables(cfg, out):
    import pandas as pd

    path = out / "table" / "all_metrics.csv"
    if not path.exists():
        return
    results = pd.read_csv(path)
    tests = results[
        (~results.split.isin(["train", "valid"])) & results.method.isin(cfg["methods"])
    ]
    ps_ablation_table(cfg, tests, out)
    rows = []
    for (task, split, method), block in tests.groupby(["task", "split", "method"]):
        energy, force = primary_metrics(task)
        rows.append(
            {
                "task": task,
                "split": split,
                "method": method,
                "label": METHOD_LABELS[method],
                "metric": "MAE" if task.startswith("rmd17_") else "RMSE",
                "energy_mean_meV": block[energy].mean(),
                "energy_std_meV": block[energy].std(ddof=1),
                "force_mean_meV_A": block[force].mean(),
                "force_std_meV_A": block[force].std(ddof=1),
                "n_energy": int(block[energy].count()),
                "n_force": int(block[force].count()),
            }
        )
    for suffix in (".csv", ".dat"):
        write_table(out / "table" / ("primary_test_metrics" + suffix), rows)


def ps_ablation_table(cfg, tests, out):
    """Report matched rMD17 test results and molecule-level summaries for each repeat."""
    import pandas as pd

    if "rmd17" not in cfg["datasets"] or not set(PS_ABLATION_METHODS).issubset(
        cfg["methods"]
    ):
        return
    metrics = ["E_MAE_meV", "E_RMSE_meV", "F_MAE_meV_A", "F_RMSE_meV_A"]
    tasks = ["rmd17_" + molecule for molecule in cfg["molecules"]]
    expected = pd.MultiIndex.from_product(
        [tasks, PS_ABLATION_METHODS], names=["task", "method"]
    )
    mask = (
        (tests["split"] == "test")
        & tests.task.isin(tasks)
        & tests.method.isin(PS_ABLATION_METHODS)
    )
    rows = []
    for (split_id, seed), block in tests.loc[mask].groupby(["split_id", "seed"]):
        values = block.set_index(["task", "method"])[metrics].reindex(expected)
        if values.isna().any().any():
            continue
        if not np.isfinite(values.to_numpy()).all() or (values < 0).any().any():
            raise ValueError("Invalid MACE-PS test MAE or RMSE")
        for method in PS_ABLATION_METHODS:
            per_molecule = values.xs(method, level="method")
            for task, scores in per_molecule.iterrows():
                rows.append(
                    dict(
                        split_id=split_id,
                        seed=seed,
                        method=method,
                        label=METHOD_LABELS[method],
                        molecule=task.removeprefix("rmd17_"),
                        **scores.to_dict(),
                    )
                )
            for label, scores in [
                ("mean", per_molecule.mean()),
                ("sample_std", per_molecule.std(ddof=1)),
            ]:
                rows.append(
                    dict(
                        split_id=split_id,
                        seed=seed,
                        method=method,
                        label=METHOD_LABELS[method],
                        molecule=label,
                        **scores.to_dict(),
                    )
                )
    if rows:
        output = out / "table" / "ps_ablation_rmd17.csv"
        temporary = output.with_suffix(".tmp.csv")
        write_table(temporary, rows)
        temporary.replace(output)


def effective_config():
    cfg = copy.deepcopy(CONFIG)
    if cfg["device"].startswith("cuda") and not torch.cuda.is_available():
        cfg["device"] = "cpu"
    if cfg["mode"] not in ["train", "report"]:
        raise ValueError("Invalid mode")
    if any(
        cfg[key] not in ["float32", "float64"]
        for key in ["dtype_rmd17", "dtype_molecular"]
    ):
        raise ValueError("Force derivatives require float32 or float64")
    if (
        not cfg["datasets"]
        or len(set(cfg["datasets"])) != len(cfg["datasets"])
        or any(x not in ["rmd17", "3bpa", "acac"] for x in cfg["datasets"])
    ):
        raise ValueError("Select unique datasets from rmd17, 3bpa and acac")
    if (
        cfg["max_ell"] != 3
        or cfg["correlation"] != 3
        or cfg["channels"] < 4
        or cfg["channels"] % 2
    ):
        raise ValueError(
            "These benchmark variants use max_ell=3, correlation=3 and even channels>=4"
        )
    if (
        not isinstance(cfg["hidden_lmax"], int)
        or isinstance(cfg["hidden_lmax"], bool)
        or cfg["hidden_lmax"] not in (1, 2, 3)
    ):
        raise ValueError("hidden_lmax must be 1, 2 or 3")
    if cfg["num_interactions"] < 2 or cfg["cutoff"] <= 0:
        raise ValueError("Invalid num_interactions or cutoff")
    if (
        not cfg["methods"]
        or len(set(cfg["methods"])) != len(cfg["methods"])
        or any(m not in METHOD_LABELS for m in cfg["methods"])
    ):
        raise ValueError("Invalid methods")
    if not cfg["repeats"] or len(
        {(r["split_id"], r["seed"]) for r in cfg["repeats"]}
    ) != len(cfg["repeats"]):
        raise ValueError("Empty or duplicate repeats")
    if any(
        not isinstance(r["split_id"], int)
        or not isinstance(r["seed"], int)
        or r["split_id"] < 1
        or r["seed"] < 0
        for r in cfg["repeats"]
    ):
        raise ValueError("split_id must be positive and seeds nonnegative")
    for key in [
        "epochs",
        "batch_size",
        "eval_batch_size",
        "eval_every",
        "threads",
        "num_bessel",
        "num_polynomial_cutoff",
        "num_interactions",
        "readout_channels",
        "channels",
        "max_ell",
        "correlation",
        "scheduler_patience",
    ]:
        if not isinstance(cfg[key], int) or isinstance(cfg[key], bool) or cfg[key] < 1:
            raise ValueError(key + " must be a positive integer")
    if (
        min(cfg["energy_weight"], cfg["force_weight"], cfg["lr"]) <= 0
        or cfg["weight_decay"] < 0
    ):
        raise ValueError(
            "Weights and learning rate must be positive; weight decay must be nonnegative"
        )
    if not 0 < cfg["lr_factor"] < 1:
        raise ValueError("lr_factor must be in (0,1)")
    cfg["energy_normalization"] = "total"
    patience = cfg["early_stopping_patience"]
    if not isinstance(patience, int) or isinstance(patience, bool) or patience < 0:
        raise ValueError(
            "early_stopping_patience must be a nonnegative integer in epochs"
        )
    decay = cfg["ema_decay"]
    if (
        isinstance(decay, bool)
        or not isinstance(decay, (int, float))
        or not math.isfinite(decay)
        or not 0 < decay < 1
    ):
        raise ValueError("ema_decay must be a finite number in (0,1)")
    if any(x not in RMD17_MOLECULES for x in cfg["molecules"]) or (
        "rmd17" in cfg["datasets"] and not cfg["molecules"]
    ):
        raise ValueError("Select valid rMD17 molecules")
    if not cfg["radial_mlp"] or any(
        not isinstance(x, int) or x < 1 for x in cfg["radial_mlp"]
    ):
        raise ValueError("radial_mlp must contain positive integer widths")
    if (
        isinstance(cfg["dpi"], bool)
        or not isinstance(cfg["dpi"], (int, float))
        or not math.isfinite(cfg["dpi"])
        or cfg["dpi"] <= 0
    ):
        raise ValueError("dpi must be a positive finite number")
    return cfg


def main():
    invocation_start = time.perf_counter()
    cfg = effective_config()
    out = Path(cfg["output_dir"]).resolve()
    for directory in [out, out / "table", out / "figure", out / "dat", out / "log"]:
        directory.mkdir(parents=True, exist_ok=True)
    setup_logger(out / "log" / "study.log")
    torch.set_num_threads(cfg["threads"])
    if hasattr(torch.backends.cuda.matmul, "fp32_precision"):
        torch.backends.cuda.matmul.fp32_precision = "ieee"
        torch.backends.cudnn.fp32_precision = "ieee"
    else:
        torch.backends.cuda.matmul.allow_tf32 = False
        torch.backends.cudnn.allow_tf32 = False
    torch.backends.cudnn.benchmark = False
    versions = package_versions()
    versions["common_parameter_reference"] = MACE_REFERENCE
    versions["mace_backend"] = "Bundled MACE implementation"
    LOG.info(
        "Device=%s GPU=%s epochs=%d models=%d",
        cfg["device"],
        versions.get("gpu", "CPU"),
        cfg["epochs"],
        len(cfg["methods"]),
    )
    LOG.info(
        "All methods share cutoff=%g basis=%d hidden_lmax=%d energy=%s weights=%g/%g weight_decay=%g",
        cfg["cutoff"],
        cfg["num_bessel"],
        cfg["hidden_lmax"],
        cfg["energy_normalization"],
        cfg["energy_weight"],
        cfg["force_weight"],
        cfg["weight_decay"],
    )
    LOG.info(
        "Fixed loss=%s: %s; losses use eV and eV/Angstrom; reported E errors are total molecular errors",
        LOSS_NAME,
        LOSS_FORMULA,
    )
    LOG.info(
        "Train/validation curves use full-set, end-of-epoch evaluation at eval_every; "
        "energy timing is the shared forward pass, force timing is the additional coordinate gradient"
    )
    LOG.info(
        "Plateau schedule: factor=%g patience=%d; validation every %d epochs; "
        "EMA=%g; early_stopping_patience=%d (0=off, unit=epochs; checked at validation); no gradient clipping/SWA",
        cfg["lr_factor"],
        cfg["scheduler_patience"],
        cfg["eval_every"],
        cfg["ema_decay"],
        cfg["early_stopping_patience"],
    )
    if CONFIG["device"].startswith("cuda") and cfg["device"] == "cpu":
        LOG.warning("CUDA unavailable; CPU execution selected")
    config_path = out / "config.json"
    if cfg["mode"] == "report":
        saved = json.loads(config_path.read_text())
        for key in cfg:
            if key.startswith("font_") or key in [
                "dpi",
                "figure_width",
                "grid_alpha",
                "parity_max_points",
            ]:
                saved[key] = cfg[key]
        saved["output_dir"] = str(out)
        jobs = json.loads((out / "jobs.json").read_text())
        for job in jobs:
            base = (
                out
                / "evaluation"
                / job["task"]
                / f"split_{job['split_id']:02d}_seed_{job['seed']}"
            )
            active_methods = methods_for_task(saved, job["task"])
            for method in active_methods:
                if (base / method / "complete.json").exists():
                    for split in ["train", "valid", *job["tests"]]:
                        plot_prediction(base / method, split, saved)
                    plot_learning(
                        out / "runs" / job["task"] / base.name / method, saved
                    )
            if all((base / m / "complete.json").exists() for m in active_methods):
                combined_parity(job, saved, out)
                energy_profiles(job, saved, out)
                comparison_learning(job, saved, out)
        summarize(saved, out)
        publication_tables(saved, out)
        atomic_json(
            out / "last_report.json",
            {"seconds": time.perf_counter() - invocation_start},
        )
        return
    if config_path.exists():
        previous = json.loads(config_path.read_text())
        left, right = dict(previous), dict(cfg)
        for key in ["mode", "resume"]:
            left.pop(key, None)
            right.pop(key, None)
        if left != right:
            raise RuntimeError("Configuration changed; select a new output_dir")
    atomic_json(config_path, cfg)
    prepare_start = time.perf_counter()
    jobs = prepare_jobs(cfg, out)
    jobs.sort(
        key=lambda j: (
            cfg["datasets"].index(
                "rmd17" if j["task"].startswith("rmd17_") else j["task"]
            ),
            (
                cfg["molecules"].index(j["task"].removeprefix("rmd17_"))
                if j["task"].startswith("rmd17_")
                else 0
            ),
            j["split_id"],
            j["seed"],
        )
    )
    for job in jobs:
        job["methods"] = methods_for_task(cfg, job["task"])
    atomic_json(out / "jobs.json", jobs)
    preparation_seconds = time.perf_counter() - prepare_start
    training_started = time.perf_counter()
    total_model_runs = sum(len(job["methods"]) for job in jobs)
    completed_model_runs = 0
    for index, job in enumerate(jobs, 1):
        LOG.info(
            "TASK %d/%d %s split=%d seed=%d; planned model runs=%d",
            index,
            len(jobs),
            job["task"],
            job["split_id"],
            job["seed"],
            total_model_runs,
        )
        groups = {
            name: read_xyz(item["path"], name in ["train", "valid"])
            for name, item in job["files"].items()
        }
        for name, item in job["files"].items():
            if file_sha(item["path"]) != item["sha256"]:
                raise RuntimeError("Prepared data changed: " + name)
        cache = {}
        for method in job["methods"]:
            local = task_config(cfg, job, method)
            torch.set_default_dtype(getattr(torch, local["dtype"]))
            if local["cutoff"] not in cache:
                stats = training_statistics(groups["train"], local)
                cache[local["cutoff"]] = (
                    stats,
                    MolecularGraphs(
                        groups["train"],
                        stats["species"],
                        local["cutoff"],
                        stats["energy_center_eV"],
                    ),
                    MolecularGraphs(
                        groups["valid"],
                        stats["species"],
                        local["cutoff"],
                        stats["energy_center_eV"],
                    ),
                )
            stats, train, valid = cache[local["cutoff"]]
            run = train_method(method, job, train, valid, stats, local, out, versions)
            evaluate_method(method, run, job, groups, stats, local, out)
            snapshot_tables(out)
        combined_parity(job, cfg, out)
        energy_profiles(job, cfg, out)
        comparison_learning(job, cfg, out)
        publication_tables(cfg, out)
        completed_model_runs += len(job["methods"])
        atomic_json(
            out / "progress.json",
            {
                "completed_tasks": index,
                "total_tasks": len(jobs),
                "completed_model_runs": completed_model_runs,
                "total_model_runs": total_model_runs,
                "elapsed_seconds": time.perf_counter() - training_started,
                "latest_task": job["task"],
            },
        )
        del groups, cache, train, valid
        gc.collect()
    training_evaluation_seconds = time.perf_counter() - training_started
    report_start = time.perf_counter()
    summarize(cfg, out)
    publication_tables(cfg, out)
    atomic_json(
        out / "study_timing.json",
        {
            "invocation_seconds": time.perf_counter() - invocation_start,
            "data_preparation_seconds": preparation_seconds,
            "training_evaluation_and_per_task_figures_seconds": training_evaluation_seconds,
            "final_report_seconds": time.perf_counter() - report_start,
            "tasks": len(jobs),
            "model_runs": total_model_runs,
            "methods": cfg["methods"],
        },
    )
    LOG.info("Completed. Outputs: %s", out)
    for handler in LOG.handlers:
        handler.flush()


RMD17_MOLECULES = (
    "aspirin",
    "azobenzene",
    "benzene",
    "ethanol",
    "malonaldehyde",
    "naphthalene",
    "paracetamol",
    "salicylic",
    "toluene",
    "uracil",
)


DESIGN_REFERENCES = {"mace": "https://github.com/ACEsuit/mace"}


class MolecularGeometry:
    def __init__(self, data, vectors, lengths, cutoff, radii):
        self.src, self.dst = data["edge_index"]
        self.z = data["node_attrs"]
        self.types = self.z.argmax(-1)
        self.batch, self.ptr = data["batch"], data["ptr"]
        self.n = self.z.shape[0]
        self.length = lengths[:, 0]
        self.unit = vectors / lengths
        self.x = self.length / cutoff
        self.env = (1 - self.x.square()).clamp_min(0).pow(3)
        element_r = radii[self.types]
        self.rho = self.length / (element_r[self.src] + element_r[self.dst])
        t = ((1.65 - self.rho) / 0.52).clamp(0, 1)
        self.bond = self.env * t.pow(3) * (10 - 15 * t + 6 * t.square())

    def pool(self, value):
        return scatter_sum(value, self.dst, dim_size=self.n)

    def pair_type(self):
        a, b = self.types[self.src], self.types[self.dst]
        high, low = torch.maximum(a, b), torch.minimum(a, b)
        return high * (high + 1) // 2 + low

    def _build_angles(self):
        edges = (self.rho < 1.65).nonzero().flatten()
        ids = edges[self.dst[edges].argsort(stable=True)]
        center = self.dst[ids]
        counts = torch.bincount(center, minlength=self.n)
        starts = counts.cumsum(0) - counts
        local = torch.arange(len(ids), device=ids.device) - starts[center]
        upper = torch.repeat_interleave(
            torch.arange(len(ids), device=ids.device), local
        )
        block_start = (local.cumsum(0) - local)[upper]
        lower = (
            starts[center[upper]]
            + torch.arange(len(upper), device=ids.device)
            - block_start
        )
        a, b = ids[lower], ids[upper]
        cosine = (self.unit[a] * self.unit[b]).sum(-1)
        return a, b, self.dst[a], cosine

    def angles(self):
        if not hasattr(self, "_angles"):
            self._angles = self._build_angles()
        return self._angles


def smooth_network(n_in, n_out, width=32):
    return nn.Sequential(nn.Linear(n_in, width), nn.SiLU(), nn.Linear(width, n_out))


def solid(ell, vector):
    return o3.spherical_harmonics(
        ell, vector, normalize=False, normalization="component"
    )


def contract_factors(block, factors, sc, attrs):
    outputs = []
    for con in block.symmetric_contractions.contractions:
        out = con.graph_opt_main(
            con.U_tensors(con.correlation), con.weights_max, factors[0], attrs
        )
        for k, (w, contract_w, contract_x) in enumerate(
            zip(con.weights, con.contractions_weighting, con.contractions_features)
        ):
            lower = contract_w(con.U_tensors(con.correlation - k - 1), w, attrs)
            out = contract_x(lower + out, factors[k + 1])
        outputs.append(out.reshape(attrs.shape[0], -1))
    projected = block.linear(torch.cat(outputs, dim=-1))
    return projected + sc if block.use_sc and sc is not None else projected


class CrossedDensityProduct(nn.Module):
    def __init__(self, cfg, species):
        super().__init__()
        channels = cfg["channels"]
        self.mixes = nn.ModuleList()
        for _ in range(cfg["num_interactions"]):
            factors = nn.ModuleList(
                [
                    nn.Linear(channels, channels, bias=False)
                    for _ in range(cfg["correlation"])
                ]
            )
            for mix in factors:
                nn.init.orthogonal_(mix.weight)
            self.mixes.append(factors)

    def product(self, layer, block, x, sc, attrs):
        factors = [mix(x.transpose(1, 2)).transpose(1, 2) for mix in self.mixes[layer]]
        return contract_factors(block, factors, sc, attrs)


def mix_channels(matrix, x):
    return matrix(x.transpose(1, 2)).transpose(1, 2)


def factor_gains(cfg, *extra):
    shape = (cfg["num_interactions"], cfg["correlation"], *extra)
    return nn.Parameter(torch.empty(shape).uniform_(-0.35, 0.35))


class RoutedShellFactors(nn.Module):
    """Select angular densities from overlapping radial shells for each product slot."""

    routing = "factor"

    def __init__(self, cfg, species):
        super().__init__()
        self.bases = CrossedDensityProduct(cfg, species)
        rank = min(12, cfg["channels"])
        self.orders = list(range(cfg["max_ell"] + 1))
        self.code = smooth_network(2 * len(species) + 1, rank)
        self.router = nn.ModuleList(
            smooth_network(cfg["channels"] + len(species), 3 * cfg["correlation"])
            for _ in self.bases.mixes
        )
        self.expand = nn.ModuleList(
            nn.ModuleList(nn.Linear(rank, cfg["channels"], bias=False) for _ in slots)
            for slots in self.bases.mixes
        )
        self.register_buffer("centers", torch.tensor([0.20, 0.48, 0.76]))

        if self.routing == "uniform":
            del self.router

    def shell_weights(self, layer, x, attrs):
        n_slots = len(self.bases.mixes[layer])
        n_shells = len(self.centers)
        if self.routing == "uniform":
            return x.new_full((x.shape[0], n_slots, n_shells), 1.0 / n_shells)
        logits = self.router[layer](torch.cat((attrs, x[..., 0]), -1))
        gates = logits.reshape(x.shape[0], n_slots, n_shells).softmax(-1)
        if self.routing == "shared":
            return gates.mean(dim=1, keepdim=True).expand_as(gates)
        return gates

    def geometry_product(self, layer, block, x, sc, attrs, g):
        shell = (-24 * (g.x[:, None] - self.centers).square()).softmax(-1) * g.env[
            :, None
        ]
        edge_code = self.code(torch.cat((g.z[g.src], g.z[g.dst], g.x[:, None]), dim=-1))
        moments = edge_code.unsqueeze(-1) * solid(self.orders, g.unit).unsqueeze(1)
        fields = []
        for weight in shell.unbind(-1):
            fields.append(
                g.pool(weight[:, None, None] * moments)
                / (1 + g.pool(weight)[:, None, None])
            )
        gates = self.shell_weights(layer, x, attrs)
        factors = []
        for matrix, expand, gate in zip(
            self.bases.mixes[layer], self.expand[layer], gates.unbind(1)
        ):
            routed = sum(
                field * w[:, None, None] for field, w in zip(fields, gate.unbind(-1))
            )
            factors.append(mix_channels(matrix, x) + mix_channels(expand, routed))
        return contract_factors(block, factors, sc, attrs)


class UniformPartitionedShellFactors(RoutedShellFactors):
    routing = "uniform"


class SharedPartitionedShellFactors(RoutedShellFactors):
    routing = "shared"


class ShellSlopeFactors(RoutedShellFactors):
    """Gaussian shell averages with switchable routing and shell-center derivatives."""

    use_slopes = True

    def __init__(self, cfg, species):
        super().__init__(cfg, species)
        if self.use_slopes:
            self.slopes = factor_gains(cfg, 3)

    def geometry_product(self, layer, block, x, sc, attrs, g):
        distance = g.x[:, None] - self.centers
        windows = (-24 * distance.square()).exp() * g.env[:, None]
        code = self.code(torch.cat((g.z[g.src], g.z[g.dst], g.x[:, None]), dim=-1))
        moment = code[..., None] * solid(self.orders, g.unit)[:, None]
        fields, slopes = [], []
        for weight, offset in zip(windows.unbind(-1), distance.unbind(-1)):
            count = 1 + g.pool(weight)
            field = g.pool(weight[:, None, None] * moment) / count[:, None, None]
            fields.append(field)
            if self.use_slopes:
                dw = 6 * offset * weight
                slope = (
                    g.pool(dw[:, None, None] * moment)
                    - g.pool(dw)[:, None, None] * field
                ) / count[:, None, None]
                slopes.append(slope)

        gates = self.shell_weights(layer, x, attrs)
        factors = []
        for slot, (matrix, expand, gate) in enumerate(
            zip(self.bases.mixes[layer], self.expand[layer], gates.unbind(1))
        ):
            if self.use_slopes:
                gain = self.slopes[layer, slot].tanh()
                mixed = sum(
                    w[:, None, None] * (f + s * v)
                    for w, f, s, v in zip(gate.unbind(-1), fields, slopes, gain)
                )
            else:
                mixed = sum(
                    w[:, None, None] * f for w, f in zip(gate.unbind(-1), fields)
                )
            factors.append(mix_channels(matrix, x) + mix_channels(expand, mixed))
        return contract_factors(block, factors, sc, attrs)


class UniformShellFactors(ShellSlopeFactors):
    routing = "uniform"
    use_slopes = False


class RoutedShellNoSlope(ShellSlopeFactors):
    use_slopes = False


class UniformShellWithSlope(ShellSlopeFactors):
    routing = "uniform"


class SharedRouteShellWithSlope(ShellSlopeFactors):
    routing = "shared"


VARIANT_CATALOG = {
    "mace_crossed_factors": (
        CrossedDensityProduct,
        "Use independent channel bases for successive ACE factors.",
        "mace",
    ),
    "mace_routed_shell_factors": (
        RoutedShellFactors,
        "Let each factor select among smooth radial-shell angular densities.",
        "mace",
    ),
    "mace_shell_slope_factors": (
        ShellSlopeFactors,
        "Factor-specific learned routing with shell-center derivatives.",
        "mace",
    ),
    "mace_shell_uniform_no_slope": (
        UniformShellFactors,
        "Uniform routing without shell-center derivatives.",
        "mace",
    ),
    "mace_shell_factor_route_no_slope": (
        RoutedShellNoSlope,
        "Factor-specific learned routing without shell-center derivatives.",
        "mace",
    ),
    "mace_shell_uniform_slope": (
        UniformShellWithSlope,
        "Uniform routing with shell-center derivatives.",
        "mace",
    ),
    "mace_shell_shared_route_slope": (
        SharedRouteShellWithSlope,
        "Average the learned routing probabilities over factors; retain derivatives.",
        "mace",
    ),
    "mace_ps_uniform": (
        UniformPartitionedShellFactors,
        "Average the three partitioned shell fields with fixed equal weights.",
        "mace",
    ),
    "mace_ps_shared": (
        SharedPartitionedShellFactors,
        "Use the mean of the factor-wise shell probabilities for every factor.",
        "mace",
    ),
}
VARIANT_SPECS = {
    name: dict(
        parent=(
            "mace_routed_shell_factors" if name in PS_ABLATION_METHODS[:2] else "mace"
        ),
        rank=rank,
        mechanism=mechanism,
        combined=False,
        reference=DESIGN_REFERENCES[ref],
    )
    for rank, (name, (_, mechanism, ref)) in enumerate(VARIANT_CATALOG.items(), 1)
}


def accuracy_speed_table(cfg, out):
    import pandas as pd

    metrics_path = out / "table" / "all_metrics.csv"
    timing_path = out / "table" / "timing.csv"
    if not metrics_path.exists() or not timing_path.exists():
        return
    metrics, timing = pd.read_csv(metrics_path), pd.read_csv(timing_path)
    keys = ["task", "split_id", "seed", "method"]
    merged = metrics.merge(
        timing[keys + ["prediction_ms_per_structure"]], on=keys, validate="many_to_one"
    )
    rows = []
    for baseline in [m for m in ["mace"] if m in cfg["methods"]]:
        ref = merged[merged.method == baseline]
        for _, row in merged[merged.method.isin(VARIANT_SPECS)].iterrows():
            base = ref[
                (ref.task == row.task)
                & (ref.split_id == row.split_id)
                & (ref.seed == row.seed)
                & (ref.split == row.split)
            ]
            if len(base) != 1:
                continue
            base = base.iloc[0]
            em, fm = primary_metrics(row.task)
            er, fr = row[em] / max(base[em], 1e-30), row[fm] / max(base[fm], 1e-30)
            prediction_time = row.prediction_ms_per_structure / max(
                base.prediction_ms_per_structure, 1e-30
            )
            rows.append(
                dict(
                    task=row.task,
                    split_id=int(row.split_id),
                    seed=int(row.seed),
                    split=row.split,
                    baseline=baseline,
                    candidate=row.method,
                    energy_improvement_percent=100 * (1 - er),
                    force_improvement_percent=100 * (1 - fr),
                    prediction_time_ratio=prediction_time,
                )
            )
    for suffix in [".csv", ".dat"]:
        write_table(out / "table" / ("accuracy_speed_comparison" + suffix), rows)
    validation = [r for r in rows if r["split"] == "valid"]
    write_table(out / "table" / "validation_candidates.csv", validation)


def methods_for_task(cfg, task):
    return list(cfg["methods"])


def task_config(cfg, job, method):
    result = copy.deepcopy(cfg)
    molecular = not job["task"].startswith("rmd17_")
    result.update(
        dtype=cfg["dtype_molecular"] if molecular else cfg["dtype_rmd17"],
        model_seed=job["seed"],
        primary_error="RMSE" if molecular else "MAE",
    )
    if method not in METHOD_LABELS:
        raise ValueError("Unknown method: " + method)
    result["architecture"] = (
        "ScaleShiftMACE" if method == "mace" else METHOD_LABELS[method]
    )
    if method in VARIANT_SPECS:
        result["variant"] = copy.deepcopy(VARIANT_SPECS[method])
    return result


def make_model(method, stats, cfg):
    seed_everything(int(cfg["model_seed"]))
    dtype = getattr(torch, cfg["dtype"])
    torch.set_default_dtype(dtype)
    hidden = o3.Irreps(
        " + ".join(
            f"{cfg['channels']}x{ell}{'e' if ell % 2 == 0 else 'o'}"
            for ell in range(cfg["hidden_lmax"] + 1)
        )
    )
    common = dict(
        r_max=cfg["cutoff"],
        num_bessel=cfg["num_bessel"],
        num_polynomial_cutoff=cfg["num_polynomial_cutoff"],
        max_ell=cfg["max_ell"],
        num_interactions=cfg["num_interactions"],
        num_elements=len(stats["species"]),
        hidden_irreps=hidden,
        MLP_irreps=o3.Irreps(f"{cfg['readout_channels']}x0e"),
        avg_num_neighbors=stats["avg_neighbors"],
        correlation=cfg["correlation"],
    )
    if method not in METHOD_LABELS:
        raise ValueError("Unknown method: " + method)
    model = MACE_ScaleShiftMACE(
        atomic_inter_scale=stats["force_rms_eV_A"],
        atomic_inter_shift=0.0,
        interaction_cls=MACE_RealAgnosticResidualInteractionBlock,
        interaction_cls_first=MACE_RealAgnosticInteractionBlock,
        atomic_energies=np.zeros(len(stats["species"])),
        atomic_numbers=stats["species"],
        gate=F.silu,
        radial_MLP=cfg["radial_mlp"],
        radial_type="bessel",
        **common,
    )
    if method in VARIANT_CATALOG:
        from ase.data import covalent_radii

        variant_cls = VARIANT_CATALOG[method][0]
        model.register_buffer(
            "covalent_radii",
            torch.tensor(covalent_radii[stats["species"]], dtype=dtype),
        )
        with torch.random.fork_rng(devices=[]):
            torch.manual_seed(int(cfg["model_seed"]) + 11001)
            model.variant = variant_cls(cfg, stats["species"])
    return model.to(device=cfg["device"], dtype=dtype)


def optimizer_for(model, cfg):
    decay, no_decay = [], []
    for name, parameter in model.named_parameters():
        product = name.startswith("products.")
        interaction = name.startswith("interactions.")
        linear = "linear.weight" in name or "skip_tp_full.weight" in name
        (decay if product or (interaction and linear) else no_decay).append(parameter)
    return torch.optim.Adam(
        [
            {
                "name": "interaction_and_product_decay",
                "params": decay,
                "weight_decay": cfg["weight_decay"],
            },
            {"name": "no_decay", "params": no_decay, "weight_decay": 0.0},
        ],
        lr=cfg["lr"],
        amsgrad=True,
    )


def model_forward(model, method, data, training=False, need_force=True, timings=None):
    if timings is not None:
        synchronize(data.pos.device)
        begin = time.perf_counter()
        output = model_forward(model, method, data, training=training, need_force=False)
        synchronize(data.pos.device)
        timings["energy_forward_seconds"] += time.perf_counter() - begin
        begin = time.perf_counter()
        if need_force:
            output["force"] = -torch.autograd.grad(
                output["energy"].sum(),
                data.pos,
                create_graph=training,
                retain_graph=training,
            )[0]
        synchronize(data.pos.device)
        timings["force_gradient_seconds"] += time.perf_counter() - begin
        return output
    data.pos.requires_grad_(True)
    graph = {
        "positions": data.pos,
        "node_attrs": data.node_attrs,
        "edge_index": data.edge_index,
        "batch": data.batch,
        "ptr": data.ptr,
        "shifts": data.pos.new_zeros((data.edge_index.shape[1], 3)),
        "unit_shifts": data.pos.new_zeros((data.edge_index.shape[1], 3)),
        "cell": data.pos.new_zeros((len(data.ptr) - 1, 3, 3)),
    }
    output = model(graph, training=training, compute_force=False, compute_stress=False)
    energy = output["energy"]
    force = (
        -torch.autograd.grad(
            energy.sum(), data.pos, create_graph=training, retain_graph=training
        )[0]
        if need_force
        else None
    )
    return {
        "energy": energy,
        "force": force,
        "interaction_energy": output.get("interaction_energy", energy),
    }


def loss_components(output, batch, cfg):
    energy = (output["energy"] - batch.y).square().mean()
    force = (output["force"] - batch.force).square().mean()
    return cfg["energy_weight"] * energy + cfg["force_weight"] * force, energy, force


def loss_value(output, batch, cfg):
    return loss_components(output, batch, cfg)[0]


def loss_from_arrays(energy, force, pe, pf, cfg):
    delta = np.asarray(pe, float) - energy
    labeled = np.isfinite(force).all(axis=(1, 2))
    force_delta = pf[labeled] - force[labeled]
    energy_loss = float(np.mean(delta**2))
    force_loss = float(np.mean(force_delta**2)) if force_delta.size else None
    weighted_e = cfg["energy_weight"] * energy_loss
    weighted_f = cfg["force_weight"] * force_loss if force_loss is not None else None
    total = weighted_e + weighted_f if weighted_f is not None else None
    return total, {
        "loss_energy": energy_loss,
        "loss_force": force_loss,
        "weighted_energy": weighted_e,
        "weighted_force": weighted_f,
        "energy_loss_fraction": weighted_e / total if total else None,
    }


def validation_score(model, method, dataset, cfg):
    synchronize(cfg["device"])
    begin = time.perf_counter()
    timings = {}
    pe, pf = predict(model, method, dataset, cfg, timings=timings)
    energy, force = reference(dataset.frames)
    energy = energy - dataset.center
    metrics = score_arrays(energy, force, pe, pf)
    loss, components = loss_from_arrays(energy, force, pe, pf, cfg)
    metrics.update(components)
    metrics.update({"eval_" + key: value for key, value in timings.items()})
    metrics["eval_seconds"] = time.perf_counter() - begin
    return loss, metrics


def log_metrics(task, method, split, epoch, loss, metrics, cfg, **timing):
    def value(key):
        item = metrics.get(key)
        return float(item) if item is not None else float("nan")

    formatted_loss = "unavailable" if loss is None else f"{loss:.9g}"
    screen = (
        f"{task} {method} split=valid epoch={epoch} loss={formatted_loss} "
        f"E_MAE={value('E_MAE_meV'):.6g} meV F_MAE={value('F_MAE_meV_A'):.6g} meV/A "
        f"E_RMSE={value('E_RMSE_meV'):.6g} meV F_RMSE={value('F_RMSE_meV_A'):.6g} meV/A "
        f"E_R2={value('E_R2'):.6g} F_R2={value('F_R2'):.6g} "
        f"best={timing.get('best_epoch', epoch)}"
    )
    LOG.info(
        "%s %s split=%s epoch=%d loss=%s E_MAE=%.6g meV F_MAE=%.6g meV/A "
        "E_RMSE=%.6g meV F_RMSE=%.6g meV/A E_MSE=%.6g meV^2 F_MSE=%.6g (meV/A)^2 "
        "E_R2=%.6g F_R2=%.6g optimization_s=%.4f energy_forward_s=%.4f "
        "force_gradient_s=%.4f evaluation_s=%.4f epoch_s=%.4f elapsed_s=%.4f "
        "parameters=%d best=%d lr=%.6g",
        task,
        method,
        split,
        epoch,
        formatted_loss,
        value("E_MAE_meV"),
        value("F_MAE_meV_A"),
        value("E_RMSE_meV"),
        value("F_RMSE_meV_A"),
        value("E_MSE_meV2"),
        value("F_MSE_meV2_A2"),
        value("E_R2"),
        value("F_R2"),
        timing.get("optimization_seconds", 0.0),
        metrics.get("eval_energy_forward_seconds", 0.0),
        metrics.get("eval_force_gradient_seconds", 0.0),
        metrics.get("eval_seconds", 0.0),
        timing.get("epoch_seconds", 0.0),
        timing.get("elapsed_seconds", 0.0),
        timing.get("parameters", 0),
        timing.get("best_epoch", epoch),
        timing.get("lr", cfg["lr"]),
        extra={"screen": split == "valid", "screen_message": screen},
    )


def train_method(method, job, train, valid, stats, cfg, out, versions):
    run = (
        out
        / "runs"
        / job["task"]
        / f"split_{job['split_id']:02d}_seed_{job['seed']}"
        / method
    )
    run.mkdir(parents=True, exist_ok=True)
    request = {
        "method": method,
        "job": job,
        "config": {k: v for k, v in cfg.items() if k not in ["mode", "resume"]},
        "statistics": stats,
        "script_sha256": file_sha(SCRIPT),
        "packages": versions,
    }
    fingerprint = digest(request)
    manifest = run / "request.json"
    if (
        manifest.exists()
        and json.loads(manifest.read_text())["fingerprint"] != fingerprint
    ):
        raise RuntimeError(
            "Code/configuration/dependencies changed; choose a new output_dir: "
            + str(run)
        )
    atomic_json(manifest, {"fingerprint": fingerprint, **request})
    completed = run / "complete.json"
    if completed.exists():
        if (
            file_sha(run / "best.pt")
            != json.loads(completed.read_text())["best_sha256"]
        ):
            raise RuntimeError("Completed checkpoint checksum mismatch")
        LOG.info("Reuse completed training %s", run)
        return run
    log_path = out / "log" / job["task"] / run.parent.name / (method + ".log")
    log_path.parent.mkdir(parents=True, exist_ok=True)
    handler = logging.FileHandler(log_path, mode="a")
    handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
    LOG.addHandler(handler)
    try:
        if cfg["device"].startswith("cuda"):
            torch.cuda.empty_cache()
            torch.cuda.reset_peak_memory_stats(cfg["device"])
        begin = time.perf_counter()
        model = make_model(method, stats, cfg)
        synchronize(cfg["device"])
        build_seconds = time.perf_counter() - begin
        parameters = sum(p.numel() for p in model.parameters())
        optimizer = optimizer_for(model, cfg)
        ema = ParameterEMA(model, cfg["ema_decay"])
        scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(
            optimizer, factor=cfg["lr_factor"], patience=cfg["scheduler_patience"]
        )
        history, start_epoch, best_epoch, elapsed_before = [], 1, 0, 0.0
        best_loss, last_valid_loss = float("inf"), None
        patience_counter, stop_training = 0, False
        latest = run / "latest.pt"
        if cfg["resume"] and latest.exists():
            saved = torch.load(latest, map_location=cfg["device"], weights_only=False)
            if saved["fingerprint"] != fingerprint:
                raise RuntimeError("Resume checkpoint fingerprint mismatch")
            model.load_state_dict(saved["model"])
            ema.load_state_dict(saved["ema"])
            optimizer.load_state_dict(saved["optimizer"])
            scheduler.load_state_dict(saved["scheduler"])
            history, best_loss, best_epoch = (
                saved["history"],
                saved["best_loss"],
                saved["best_epoch"],
            )
            last_valid_loss = saved["last_valid_loss"]
            patience_counter = saved["patience_counter"]
            stop_training = saved["early_stopped"]
            start_epoch, elapsed_before = saved["epoch"] + 1, saved["train_seconds"]
            random.setstate(saved["rng"]["python"])
            np.random.set_state(saved["rng"]["numpy"])
            torch.set_rng_state(saved["rng"]["torch"].cpu())
            if torch.cuda.is_available() and saved["rng"]["cuda"] is not None:
                torch.cuda.set_rng_state_all([x.cpu() for x in saved["rng"]["cuda"]])
            LOG.info("Resume %s at epoch %d", run, start_epoch)
        elif latest.exists() or (run / "best.pt").exists():
            raise RuntimeError(
                "Incomplete output exists with resume=False; use a new output_dir"
            )
        LOG.info(
            "Training %s %s: parameters=%d build_s=%.4f dtype=%s loss_name=%s; %s; selection=validation_loss",
            job["task"],
            method,
            parameters,
            build_seconds,
            cfg["dtype"],
            LOSS_NAME,
            LOSS_FORMULA,
        )
        dtype = getattr(torch, cfg["dtype"])
        synchronize(cfg["device"])
        train_start = time.perf_counter()
        for epoch in range(start_epoch, cfg["epochs"] + 1):
            if stop_training:
                break
            if last_valid_loss is not None:
                scheduler.step(last_valid_loss)
            model.train()
            order = np.random.default_rng(
                np.random.SeedSequence([job["seed"], epoch, 2187])
            ).permutation(len(train))
            totals, count = np.zeros(3), 0
            synchronize(cfg["device"])
            epoch_start = time.perf_counter()
            last_progress = epoch_start
            steps = math.ceil(len(order) / cfg["batch_size"])
            for step, offset in enumerate(range(0, len(order), cfg["batch_size"]), 1):
                ids = order[offset : offset + cfg["batch_size"]]
                batch = train.batch(ids, cfg["device"], dtype)
                optimizer.zero_grad(set_to_none=True)
                output = model_forward(model, method, batch, training=True)
                loss, energy_loss, force_loss = loss_components(output, batch, cfg)
                if not torch.isfinite(loss):
                    raise FloatingPointError(
                        f"Nonfinite training loss: {job['task']} {method} epoch={epoch} batch={step}"
                    )
                loss.backward()
                optimizer.step()
                ema.update(model)
                totals += np.array(
                    [loss.item(), energy_loss.item(), force_loss.item()]
                ) * len(ids)
                count += len(ids)
                if time.perf_counter() - last_progress >= 30:
                    LOG.info(
                        "%s %s epoch=%d batch=%d/%d loss_name=%s optimization_loss=%.9g elapsed_s=%.3f",
                        job["task"],
                        method,
                        epoch,
                        step,
                        steps,
                        LOSS_NAME,
                        totals[0] / count,
                        time.perf_counter() - epoch_start,
                        extra={"screen": False},
                    )
                    last_progress = time.perf_counter()
                del batch, output, loss, energy_loss, force_loss
            synchronize(cfg["device"])
            row = {
                "epoch": epoch,
                "task": job["task"],
                "dataset": job["task"],
                "method": method,
                "split_id": job["split_id"],
                "seed": job["seed"],
                "loss_name": LOSS_NAME,
                "loss_definition": LOSS_FORMULA,
                "energy_normalization": cfg["energy_normalization"],
                "evaluation_weights": "EMA",
                "train_optimization_loss": totals[0] / count,
                "train_optimization_energy_component": totals[1] / count,
                "train_optimization_force_component": totals[2] / count,
                "train_loss": None,
                "valid_loss": None,
                "valid_selection": None,
                "lr": optimizer.param_groups[0]["lr"],
                "energy_weight": cfg["energy_weight"],
                "force_weight": cfg["force_weight"],
                "optimization_seconds": time.perf_counter() - epoch_start,
                "optimizer_steps": epoch * steps,
                "parameters": parameters,
            }
            evaluated = epoch % cfg["eval_every"] == 0 or epoch == cfg["epochs"]
            if evaluated:
                with ema.average(model):
                    train_loss, train_metrics = validation_score(
                        model, method, train, cfg
                    )
                    val_loss, metrics = validation_score(model, method, valid, cfg)
                    if not np.isfinite(train_loss) or not np.isfinite(val_loss):
                        raise FloatingPointError(
                            "Nonfinite end-of-epoch evaluation loss"
                        )
                    last_valid_loss = val_loss
                    row.update(
                        train_loss=train_loss,
                        valid_loss=val_loss,
                        valid_selection=val_loss,
                        **{"train_" + k: v for k, v in train_metrics.items()},
                        **{"valid_" + k: v for k, v in metrics.items()},
                    )
                    improved = val_loss < best_loss
                    if improved:
                        best_loss, best_epoch = val_loss, epoch
                        patience_counter = 0
                    else:
                        patience_counter = epoch - best_epoch
                    stop_training = (
                        cfg["early_stopping_patience"] > 0
                        and patience_counter >= cfg["early_stopping_patience"]
                    )
                    if improved or epoch == cfg["epochs"] or stop_training:
                        checkpoint = {
                            "model": cpu_state(model),
                            "method": method,
                            "stats": stats,
                            "config": dict(cfg),
                            "epoch": epoch,
                            "valid_loss": val_loss,
                            "selection": "validation_loss",
                            "fingerprint": fingerprint,
                            "loss_name": LOSS_NAME,
                            "lr": row["lr"],
                            "weights": "EMA",
                        }
                        if improved:
                            save_torch(run / "best.pt", checkpoint)
                        if epoch == cfg["epochs"] or stop_training:
                            save_torch(run / "last.pt", checkpoint)
            previous = history[-1] if history else {}
            for total_key, step_key in [
                ("cumulative_optimization_seconds", "optimization_seconds"),
                ("cumulative_train_eval_seconds", "train_eval_seconds"),
                ("cumulative_valid_eval_seconds", "valid_eval_seconds"),
            ]:
                row[total_key] = previous.get(total_key, 0.0) + row.get(step_key, 0.0)
            patience_counter = epoch - best_epoch if best_epoch else 0
            row["patience_counter"] = patience_counter
            row["early_stopping_unit"] = "epochs"
            row["early_stopped"] = stop_training
            row["epoch_seconds"] = time.perf_counter() - epoch_start
            row["elapsed_seconds"] = elapsed_before + time.perf_counter() - train_start
            history.append(row)
            if evaluated:
                for split, split_loss, split_metrics in [
                    ("train", train_loss, train_metrics),
                    ("valid", val_loss, metrics),
                ]:
                    log_metrics(
                        job["task"],
                        method,
                        split,
                        epoch,
                        split_loss,
                        split_metrics,
                        cfg,
                        optimization_seconds=row["optimization_seconds"],
                        epoch_seconds=row["epoch_seconds"],
                        elapsed_seconds=row["elapsed_seconds"],
                        parameters=parameters,
                        best_epoch=best_epoch,
                        lr=row["lr"],
                    )
                write_table(run / "history.csv", history)
                write_table(run / "history.dat", history)
                export_history(run, history, cfg, out)
                synchronize(cfg["device"])
                elapsed = elapsed_before + time.perf_counter() - train_start
                save_torch(
                    run / "latest.pt",
                    {
                        "model": model.state_dict(),
                        "ema": ema.state_dict(),
                        "optimizer": optimizer.state_dict(),
                        "scheduler": scheduler.state_dict(),
                        "history": history,
                        "epoch": epoch,
                        "best_epoch": best_epoch,
                        "best_loss": best_loss,
                        "last_valid_loss": last_valid_loss,
                        "patience_counter": patience_counter,
                        "early_stopping_unit": "epochs",
                        "early_stopped": stop_training,
                        "train_seconds": elapsed,
                        "loss_name": LOSS_NAME,
                        "fingerprint": fingerprint,
                        "rng": {
                            "python": random.getstate(),
                            "numpy": np.random.get_state(),
                            "torch": torch.get_rng_state(),
                            "cuda": (
                                torch.cuda.get_rng_state_all()
                                if torch.cuda.is_available()
                                else None
                            ),
                        },
                    },
                )
            else:
                LOG.info(
                    "%s %s split=train_optimization epoch=%d loss_name=%s loss=%.9g "
                    "optimization_s=%.4f elapsed_s=%.4f parameters=%d lr=%.6g",
                    job["task"],
                    method,
                    epoch,
                    LOSS_NAME,
                    row["train_optimization_loss"],
                    row["optimization_seconds"],
                    row["elapsed_seconds"],
                    parameters,
                    row["lr"],
                    extra={"screen": False},
                )
            if stop_training:
                LOG.info(
                    "Early stopping dataset=%s model=%s epoch=%d: %d epochs without validation-loss improvement; best_epoch=%d",
                    job["task"],
                    method,
                    epoch,
                    patience_counter,
                    best_epoch,
                )
                break
        synchronize(cfg["device"])
        elapsed = elapsed_before + time.perf_counter() - train_start
        peak = (
            torch.cuda.max_memory_allocated(cfg["device"]) / 1024**3
            if cfg["device"].startswith("cuda")
            else 0.0
        )
        atomic_json(
            completed,
            {
                "method": method,
                "parameters": parameters,
                "build_seconds": build_seconds,
                "train_seconds": elapsed,
                "optimization_seconds": history[-1]["cumulative_optimization_seconds"],
                "train_eval_seconds": history[-1]["cumulative_train_eval_seconds"],
                "valid_eval_seconds": history[-1]["cumulative_valid_eval_seconds"],
                "model_seconds": build_seconds + elapsed,
                "loss_name": LOSS_NAME,
                "loss_definition": LOSS_FORMULA,
                "timing_scope": "train_seconds includes optimization, monitoring and checkpoints; energy/force evaluation timings share one forward",
                "best_epoch": best_epoch,
                "epochs_completed": history[-1]["epoch"],
                "early_stopped": stop_training,
                "early_stopping_patience": cfg["early_stopping_patience"],
                "early_stopping_unit": "epochs",
                "patience_counter": patience_counter,
                "mace_parameter_reference": MACE_REFERENCE,
                "best_validation_loss": best_loss,
                "selection": "validation_loss",
                "peak_allocated_GiB": peak,
                "best_sha256": file_sha(run / "best.pt"),
            },
        )
        LOG.info(
            "Completed %s %s: parameters=%d build_s=%.4f training_wall_s=%.4f "
            "optimization_s=%.4f train_monitor_s=%.4f valid_monitor_s=%.4f model_s=%.4f best=%d loss_name=%s",
            job["task"],
            method,
            parameters,
            build_seconds,
            elapsed,
            history[-1]["cumulative_optimization_seconds"],
            history[-1]["cumulative_train_eval_seconds"],
            history[-1]["cumulative_valid_eval_seconds"],
            build_seconds + elapsed,
            best_epoch,
            LOSS_NAME,
        )
        del model, optimizer, scheduler, ema
        gc.collect()
        if cfg["device"].startswith("cuda"):
            torch.cuda.empty_cache()
        return run
    finally:
        LOG.removeHandler(handler)
        handler.close()


def plotting_setup(cfg):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from cycler import cycler

    available = {f.name for f in font_manager.fontManager.ttflist}
    families = [name for name in cfg["font_families"] if name in available]
    if not families:
        families = ["DejaVu Sans"]
    plt.rcParams.update(
        {
            "font.family": families,
            "font.size": cfg["font_size"],
            "axes.labelsize": cfg["font_xlabel"],
            "axes.titlesize": cfg["font_title"],
            "xtick.labelsize": cfg["font_xtick"],
            "ytick.labelsize": cfg["font_ytick"],
            "legend.fontsize": cfg["font_legend"],
            "figure.titlesize": cfg["font_suptitle"],
            "axes.prop_cycle": cycler(color=TAB_COLORS),
            "axes.spines.top": False,
            "axes.spines.right": False,
            "savefig.dpi": cfg["dpi"],
            "axes.unicode_minus": True,
        }
    )
    return plt


def finish_figure(fig, prefix, cfg):
    prefix = Path(prefix)
    root = Path(cfg["output_dir"]).resolve()
    try:
        relative = prefix.resolve().relative_to(root / "evaluation")
    except ValueError:
        pass
    else:
        destination = root / "figure" / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        for data in prefix.parent.glob(prefix.name + "*.dat"):
            shutil.copyfile(data, destination.parent / data.name)
        prefix = destination
    prefix.parent.mkdir(parents=True, exist_ok=True)
    for axis in fig.axes:
        axis.xaxis.label.set_fontsize(cfg["font_xlabel"])
        axis.yaxis.label.set_fontsize(cfg["font_ylabel"])
        axis.title.set_fontsize(cfg["font_title"])
        axis.tick_params(axis="x", labelsize=cfg["font_xtick"])
        axis.tick_params(axis="y", labelsize=cfg["font_ytick"])
        axis.xaxis.get_offset_text().set_fontsize(cfg["font_xtick"])
        axis.yaxis.get_offset_text().set_fontsize(cfg["font_ytick"])
        if axis.get_label() == "<colorbar>":
            axis.yaxis.label.set_fontsize(cfg["font_colorbar"])
        for annotation in axis.texts:
            annotation.set_fontsize(
                cfg["font_panel"]
                if annotation.get_gid() == "panel"
                else cfg["font_text"]
            )
        legend = axis.get_legend()
        if legend:
            for label in legend.get_texts():
                label.set_fontsize(cfg["font_legend"])
            legend.get_title().set_fontsize(cfg["font_legend"])
    for annotation in fig.texts:
        annotation.set_fontsize(cfg["font_text"])
    if getattr(fig, "_suptitle", None) is not None:
        fig._suptitle.set_fontsize(cfg["font_suptitle"])
    large_legend = any(len(legend.get_texts()) > 6 for legend in fig.legends)
    if large_legend:
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for legend in fig.legends:
            height = legend.get_window_extent(renderer).height / fig.bbox.height
            legend.set_bbox_to_anchor((0.5, 1.02 + height), transform=fig.transFigure)
    fig.tight_layout(rect=(0, 0, 1, 0.88) if fig.legends and not large_legend else None)
    fig.savefig(
        str(prefix) + ".jpg", dpi=cfg["dpi"], bbox_inches="tight", facecolor="white"
    )
    for data in prefix.parent.glob(prefix.name + "*.dat"):
        try:
            relative = data.resolve().relative_to(root)
        except ValueError:
            continue
        target = root / "dat" / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.resolve() != data.resolve():
            shutil.copyfile(data, target)
    import matplotlib.pyplot as plt

    plt.close(fig)


def evaluate_method(method, run, job, groups, stats, cfg, out):
    destination = (
        out
        / "evaluation"
        / job["task"]
        / f"split_{job['split_id']:02d}_seed_{job['seed']}"
        / method
    )
    destination.mkdir(parents=True, exist_ok=True)
    complete = destination / "complete.json"
    checksum = file_sha(run / "best.pt")
    if complete.exists():
        if json.loads(complete.read_text())["checkpoint_sha256"] != checksum:
            raise RuntimeError("Evaluation checksum mismatch; use a new output_dir")
        LOG.info("Reuse completed evaluation %s", destination)
        return
    evaluation_start = time.perf_counter()
    model, saved = load_best(run, cfg)
    timing = {
        **json.loads((run / "complete.json").read_text()),
        "task": job["task"],
        "split_id": job["split_id"],
        "seed": job["seed"],
        "prediction_batch_size": cfg["eval_batch_size"],
        "prediction_timing_scope": "validation_batch_prediction; includes_transfer_force_gradients_and_component_synchronization; excludes_neighbor_build; no_warmup",
    }
    rows = []
    for split, frames in groups.items():
        graphs = MolecularGraphs(
            frames, stats["species"], cfg["cutoff"], stats["energy_center_eV"]
        )
        synchronize(cfg["device"])
        begin = time.perf_counter()
        split_timing = {}
        pe, pf = predict(model, method, graphs, cfg, timings=split_timing)
        synchronize(cfg["device"])
        seconds = time.perf_counter() - begin
        if split == "valid":
            timing["prediction_ms_per_structure"] = 1000 * seconds / len(frames)
            timing["prediction_frames"] = len(frames)
        energy, force = reference(frames)
        relative_energy = energy - stats["energy_center_eV"]
        metrics = score_arrays(relative_energy, force, pe, pf)
        selected_loss, loss_metrics = loss_from_arrays(
            relative_energy, force, pe, pf, cfg
        )
        metrics.update(loss_metrics)
        metrics.update({"eval_" + key: value for key, value in split_timing.items()})
        metrics["eval_seconds"] = time.perf_counter() - begin
        timing[split + "_prediction_seconds"] = seconds
        timing[split + "_energy_forward_seconds"] = split_timing[
            "energy_forward_seconds"
        ]
        timing[split + "_force_gradient_seconds"] = split_timing[
            "force_gradient_seconds"
        ]
        rows.append(
            {
                "task": job["task"],
                "split_id": job["split_id"],
                "seed": job["seed"],
                "method": method,
                "split": split,
                "frames": len(frames),
                "atoms": len(frames[0]),
                "dtype": cfg["dtype"],
                "best_epoch": saved["epoch"],
                "epoch": saved["epoch"],
                "energy_weight": cfg["energy_weight"],
                "force_weight": cfg["force_weight"],
                "primary_error": cfg["primary_error"],
                "prediction_seconds": seconds,
                "loss_name": LOSS_NAME,
                "loss_definition": LOSS_FORMULA,
                "loss": selected_loss,
                "parameters": timing["parameters"],
                "train_seconds": timing["train_seconds"],
                "model_seconds": timing["model_seconds"],
                "energy_normalization": cfg["energy_normalization"],
                "selection": "validation_loss",
                "architecture": cfg["architecture"],
                **metrics,
            }
        )
        np.savez_compressed(
            destination / (split + ".npz"),
            energy_reference_eV=energy,
            energy_reference_relative_eV=relative_energy,
            energy_prediction_relative_eV=pe,
            energy_prediction_eV=pe + stats["energy_center_eV"],
            forces_reference_eV_A=force,
            forces_prediction_eV_A=pf,
            energy_center_eV=stats["energy_center_eV"],
        )
        labeled = np.isfinite(force).all(axis=(1, 2))
        force_rmse = np.full(len(frames), np.nan)
        force_rmse[labeled] = 1000 * np.sqrt(
            np.mean((pf[labeled] - force[labeled]) ** 2, axis=(1, 2))
        )
        write_dat(
            destination / (split + "_structures.dat"),
            np.column_stack(
                [
                    np.arange(len(frames)),
                    relative_energy * 1000,
                    pe * 1000,
                    (pe - relative_energy) * 1000,
                    force_rmse,
                ]
            ),
            "frame\tE_reference_relative_meV\tE_prediction_relative_meV\tE_error_meV\tF_component_RMSE_meV_A",
        )
        plot_prediction(destination, split, cfg)
        log_metrics(
            job["task"],
            method,
            "best_" + split,
            saved["epoch"],
            selected_loss,
            metrics,
            cfg,
            elapsed_seconds=timing["model_seconds"]
            + time.perf_counter()
            - evaluation_start,
            parameters=timing["parameters"],
            best_epoch=saved["epoch"],
            lr=saved.get("lr", cfg["lr"]),
        )
    write_table(destination / "metrics.csv", rows)
    write_table(destination / "metrics.dat", rows)
    plot_learning(run, cfg)
    timing["final_evaluation_scope"] = (
        "best-checkpoint rebuild, graph construction, predictions, metrics, plots and exports"
    )
    timing["final_evaluation_seconds"] = time.perf_counter() - evaluation_start
    timing["model_and_evaluation_seconds"] = (
        timing["model_seconds"] + timing["final_evaluation_seconds"]
    )
    LOG.info(
        "%s %s timing: parameters=%d build_s=%.4f training_wall_s=%.4f final_evaluation_s=%.4f total_s=%.4f",
        job["task"],
        method,
        timing["parameters"],
        timing["build_seconds"],
        timing["train_seconds"],
        timing["final_evaluation_seconds"],
        timing["model_and_evaluation_seconds"],
    )
    timing["dataset"] = job["task"]
    timing["model"] = method
    timing["total_seconds"] = timing["model_and_evaluation_seconds"]
    for row in rows:
        row["total_seconds"] = timing["total_seconds"]
    write_table(destination / "metrics.csv", rows)
    write_table(destination / "metrics.dat", rows)
    atomic_json(destination / "timing.json", timing)
    snapshot_tables(out)
    atomic_json(complete, {"checkpoint_sha256": checksum, "completed": True})
    del model, graphs
    gc.collect()
    if cfg["device"].startswith("cuda"):
        torch.cuda.empty_cache()


def primary_metrics(task):
    return (
        ("E_MAE_meV", "F_MAE_meV_A")
        if task.startswith("rmd17_")
        else ("E_RMSE_meV", "F_RMSE_meV_A")
    )


def comparison_learning(job, cfg, out, methods=None, stem="comparison_learning"):
    methods = list(MAIN_METHODS if methods is None else methods)
    colors = METHOD_COLORS
    import pandas as pd

    plt = plotting_setup(cfg)
    base = (
        out / "runs" / job["task"] / f"split_{job['split_id']:02d}_seed_{job['seed']}"
    )
    energy_metric, force_metric = primary_metrics(job["task"])
    rows = []
    fig, axes = plt.subplots(2, 2, figsize=(cfg["figure_width"] * 1.15, 6.0))
    for method in methods:
        if method not in cfg["methods"]:
            continue
        path = base / method / "history.csv"
        if not path.exists():
            continue
        data = pd.read_csv(path).dropna(subset=["valid_loss"])
        for _, row in data.iterrows():
            rows.append(
                {
                    "method": method,
                    "epoch": int(row.epoch),
                    "elapsed_hours": row.elapsed_seconds / 3600,
                    "energy_error_meV": row["valid_" + energy_metric],
                    "force_error_meV_A": row["valid_" + force_metric],
                    "selection_score": row.valid_selection,
                    "loss_name": row.loss_name,
                    "loss_definition": row.loss_definition,
                }
            )
        for column, metric in enumerate([energy_metric, force_metric]):
            values = data["valid_" + metric]
            for panel, x in [(0, data.epoch), (1, data.elapsed_seconds / 3600)]:
                axes[panel, column].plot(
                    x, values, color=colors[method], label=METHOD_LABELS[method], lw=1.2
                )
                axes[panel, column].set_yscale("log")
    metric_label = "MAE" if job["task"].startswith("rmd17_") else "RMSE"
    for panel in range(2):
        for column in range(2):
            ax = axes[panel, column]
            ax.set_xlabel("Epoch" if panel == 0 else "Elapsed training time (h)")
            ax.set_ylabel(
                ("Energy " + metric_label + " (meV)")
                if column == 0
                else ("Force " + metric_label + " (meV/Angstrom)")
            )
            ax.grid(alpha=cfg["grid_alpha"])
    handles, labels = axes[0, 0].get_legend_handles_labels()
    if handles:
        fig.legend(
            handles, labels, loc="upper center", ncol=min(5, len(labels)), frameon=False
        )
    prefix = out / "figure" / job["task"] / base.name / stem
    write_table(Path(str(prefix) + ".dat"), rows)
    finish_figure(fig, prefix, cfg)


def export_history(run, history, cfg, out):
    relative = run.relative_to(out / "runs")
    for suffix in (".csv", ".dat"):
        write_table(out / "table" / relative / ("history" + suffix), history)
    write_table(out / "dat" / "runs" / relative / "history.dat", history)
    snapshot_tables(out)


def snapshot_tables(out):
    import pandas as pd

    paths = sorted((out / "evaluation").glob("*/*/*/metrics.csv"))
    if paths:
        data = pd.concat([pd.read_csv(p) for p in paths], ignore_index=True)
        for suffix in (".csv", ".dat"):
            write_table(
                out / "table" / ("all_metrics" + suffix), data.to_dict("records")
            )
    histories = sorted((out / "runs").glob("*/*/*/history.csv"))
    if histories:
        data = pd.concat([pd.read_csv(p) for p in histories], ignore_index=True)
        for suffix in (".csv", ".dat"):
            write_table(
                out / "table" / ("epoch_metrics" + suffix), data.to_dict("records")
            )
        write_table(out / "dat" / "epoch_metrics.dat", data.to_dict("records"))
    paths = sorted((out / "evaluation").glob("*/*/*/timing.json"))
    if paths:
        rows = [json.loads(path.read_text()) for path in paths]
        data = pd.DataFrame(rows)
        for suffix in (".csv", ".dat"):
            write_table(out / "table" / ("dataset_model_times" + suffix), rows)
        grouped = data.groupby(["task", "method"], as_index=False).agg(
            runs=("seed", "count"),
            total_seconds=("total_seconds", "sum"),
            training_seconds=("train_seconds", "sum"),
            optimization_seconds=("optimization_seconds", "sum"),
            build_seconds=("build_seconds", "sum"),
            final_evaluation_seconds=("final_evaluation_seconds", "sum"),
            parameters=("parameters", "max"),
        )
        for suffix in (".csv", ".dat"):
            write_table(
                out / "table" / ("dataset_model_total_time" + suffix),
                grouped.to_dict("records"),
            )
        write_table(
            out / "dat" / "dataset_model_total_time.dat", grouped.to_dict("records")
        )


if __name__ == "__main__":
    try:
        main()
    except Exception:
        LOG.exception(
            "Benchmark interrupted; unchanged settings can resume from latest optimizer checkpoints"
        )
        raise
