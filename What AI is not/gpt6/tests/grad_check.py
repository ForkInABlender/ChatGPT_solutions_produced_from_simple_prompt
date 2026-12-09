# Dylan Kenneth Eliot & Kiro-dev

"""Numerical gradient check for the hand-rolled backward pass."""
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
print("loss:", loss)

keys = sorted(m.p.keys())
# subsample entries for speed
max_checks_per_param = 4
worst = 0.0
for k in keys:
    p = m.p[k]
    flat = p.reshape(-1)
    n = min(max_checks_per_param, flat.size)
    idxs = rng.choice(flat.size, size=n, replace=False) if flat.size > n else np.arange(flat.size)
    for i in idxs:
        old = flat[i]
        h = 1e-4 * max(abs(old), 1e-2)
        flat[i] = old + h
        lp, _ = m.forward(x, y)
        flat[i] = old - h
        lm, _ = m.forward(x, y)
        flat[i] = old
        num = (lp - lm) / (2 * h)
        ana = m.grads[k].reshape(-1)[i]
        denom = max(abs(num) + abs(ana), 1e-8)
        rel = abs(num - ana) / denom
        if abs(num) + abs(ana) > 1e-6:
            worst = max(worst, rel)
        if rel > 1e-3 and abs(num) + abs(ana) > 1e-6:
            print(f"MISMATCH {k}[{i}]: num={num:.6e} ana={ana:.6e} rel={rel:.2e}")
print(f"worst relative error: {worst:.3e}")
print("PASS" if worst < 1e-3 else "FAIL")
