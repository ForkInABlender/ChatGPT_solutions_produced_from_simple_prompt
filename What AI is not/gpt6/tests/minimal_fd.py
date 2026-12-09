# Dylan Kenneth Eliot & Kiro-dev

"""Full-model fd on the smallest possible GPT; report worst params."""
import numpy as np
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from gpt6.model import GPT, GPTConfig

rng = np.random.default_rng(7)
cfg = GPTConfig(vocab_size=16, block_size=4, n_layer=1, n_head=1, n_embd=4)
m = GPT(cfg, seed=3)
x = rng.integers(0, 16, size=(2, 4))
y = rng.integers(0, 16, size=(2, 4))
loss, caches = m.forward(x, y)
m.backward(caches, y)
print("loss", loss)

for k in sorted(m.p):
    p = m.p[k]
    ana = m.grads[k]
    num = np.zeros_like(p)
    it = np.ndindex(*p.shape)
    for i in it:
        old = p[i]; h = 1e-5
        p[i] = old + h; lp, _ = m.forward(x, y)
        p[i] = old - h; lm, _ = m.forward(x, y)
        p[i] = old
        num[i] = (lp - lm) / (2 * h)
    denom = np.abs(num) + np.abs(ana) + 1e-15
    rel = (np.abs(num - ana) / denom).max()
    print(f"{k:12s} max rel err {rel:.3e}  num[0]={num.flatten()[0]: .6e} ana[0]={ana.flatten()[0]: .6e}")
