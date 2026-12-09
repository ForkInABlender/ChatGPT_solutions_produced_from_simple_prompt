# Dylan Kenneth Eliot & Kiro-dev

"""Focused fd test: vary h, check one weight + one bias per layer."""
import numpy as np
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from gpt6.model import GPT, GPTConfig

rng = np.random.default_rng(7)
cfg = GPTConfig(vocab_size=64, block_size=8, n_layer=2, n_head=2, n_embd=16)
m = GPT(cfg, seed=3)
x = rng.integers(0, 64, size=(3, 8))
y = rng.integers(0, 64, size=(3, 8))

loss, caches = m.forward(x, y)
m.backward(caches, y)

def num_grad(k, i, h):
    p = m.p[k]; flat = p.reshape(-1); old = flat[i]
    flat[i] = old + h; lp, _ = m.forward(x, y)
    flat[i] = old - h; lm, _ = m.forward(x, y)
    flat[i] = old
    return (lp - lm) / (2 * h)

for k in ["l0_wqkv", "l0_bproj", "l1_bfproj", "wte", "lnfg"]:
    p = m.p[k].reshape(-1)
    i = int(rng.integers(0, p.size))
    for h in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]:
        ng = num_grad(k, i, h * max(1.0, 1)) if False else num_grad(k, i, h)
        # use fixed h directly
    for h in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]:
        ng = num_grad(k, i, h)
        ag = m.grads[k].reshape(-1)[i]
        print(f"{k}[{i}] h={h:.0e} num={ng: .8e} ana={ag: .8e} rel={abs(ng-ag)/max(abs(ng)+abs(ag),1e-12):.2e}")
    print()
