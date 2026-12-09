# Dylan Kenneth Eliot & Kiro-dev

"""Unit grad checks for layernorm, gelu, attention path in isolation."""
import numpy as np
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from gpt6.model import (layernorm_forward, layernorm_backward, gelu, gelu_grad)

rng = np.random.default_rng(0)

# ---- layernorm
x = rng.normal(size=(3, 5, 8))
g_ = rng.normal(size=8)
b_ = rng.normal(size=8)
out, cache = layernorm_forward(x, g_, b_)
dy = rng.normal(size=x.shape)

def loss_ln():
    o, _ = layernorm_forward(x, g_, b_)
    return (o * dy).sum()

dx, dg, db = layernorm_backward(cache, g_, dy)

def fd(f, arr, h=1e-6):
    num = np.zeros_like(arr)
    flat = arr.reshape(-1); nf = num.reshape(-1)
    for i in range(flat.size):
        old = flat[i]
        flat[i] = old + h; lp = f()
        flat[i] = old - h; lm = f()
        flat[i] = old
        nf[i] = (lp - lm) / (2 * h)
    return num

num_dx = fd(loss_ln, x)
print("LN dx rel err:", np.abs(num_dx - dx).sum() / (np.abs(num_dx) + np.abs(dx) + 1e-12).sum())
num_dg = fd(loss_ln, g_)
print("LN dg rel err:", np.abs(num_dg - dg).sum() / (np.abs(num_dg) + np.abs(dg) + 1e-12).sum())

# ---- gelu
z = rng.normal(size=(4, 6)) * 2
dz = rng.normal(size=z.shape)
ana = gelu_grad(z, dz)
num = np.zeros_like(z)
for i in np.ndindex(*z.shape):
    old = z[i]
    e = 1e-6
    z[i] = old + e; lp = (gelu(z) * dz).sum()
    z[i] = old - e; lm = (gelu(z) * dz).sum()
    z[i] = old
    num[i] = (lp - lm) / (2 * e)
print("gelu rel err:", np.abs(num - ana).sum() / (np.abs(num) + np.abs(ana) + 1e-12).sum())

# ---- masked softmax attention, single head, one layer of qkv/proj
B, T, C = 2, 5, 12
Wq = rng.normal(0, 0.3, (C, C)); Wk = rng.normal(0, 0.3, (C, C)); Wv = rng.normal(0, 0.3, (C, C))
Wp = rng.normal(0, 0.3, (C, C))
xin = rng.normal(size=(B, T, C))
keep = np.tril(np.ones((T, T), bool))

def attn_loss():
    q = xin @ Wq; k = xin @ Wk; v = xin @ Wv
    att = (q @ k.transpose(0, 2, 1)) / np.sqrt(C)
    att = np.where(keep, att, -1e30)
    e = np.exp(att - att.max(-1, keepdims=True))
    p = e / e.sum(-1, keepdims=True)
    o = (p @ v) @ Wp
    return (o ** 2).sum()

# analytic
q = xin @ Wq; k = xin @ Wk; v = xin @ Wv
att = (q @ k.transpose(0, 2, 1)) / np.sqrt(C)
att = np.where(keep, att, -1e30)
e = np.exp(att - att.max(-1, keepdims=True))
p = e / e.sum(-1, keepdims=True)
o = (p @ v) @ Wp
do = 2 * o
dao = do @ Wp.T
dp = dao @ v.transpose(0, 2, 1)
datt = p * (dp - (dp * p).sum(-1, keepdims=True))
datt = datt * keep
datt /= np.sqrt(C)
dq = datt @ k
dk = datt.transpose(0, 2, 1) @ q
dv = p.transpose(0, 2, 1) @ dao
dx = dq @ Wq.T + dk @ Wk.T + dv @ Wv.T

num_dx2 = np.zeros_like(xin)
for idx_ in [(bb, tt, cc) for bb in range(B) for tt in range(T) for cc in range(C)]:
    old = xin[idx_]; h = 1e-6
    xin[idx_] = old + h; lp = attn_loss()
    xin[idx_] = old - h; lm = attn_loss()
    xin[idx_] = old
    num_dx2[idx_] = (lp - lm) / (2 * h)
print("attn dx rel err:", np.abs(num_dx2 - dx).sum() / (np.abs(num_dx2) + np.abs(dx) + 1e-12).sum())
