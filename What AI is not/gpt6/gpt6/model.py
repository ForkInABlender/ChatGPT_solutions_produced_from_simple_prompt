# Dylan Kenneth Eliot & Kiro-dev

"""GPT-style decoder-only transformer in pure numpy + scipy.

scipy is used where it matters numerically:
  - scipy.special.log_softmax   -> stable log-probabilities for loss & sampling
  - scipy.special.xlogy         -> cross-entropy
  - scipy.sparse.csr_array      -> causal attention mask
"""

import numpy as np
from scipy.special import log_softmax, xlogy, erf
from scipy.sparse import csr_array

SQRT2 = np.sqrt(2.0)


# ---------------------------------------------------------------- activations

def gelu(x):
    return 0.5 * x * (1.0 + erf(x / SQRT2))


def gelu_grad(x, dy):
    u = x / SQRT2
    pdf = np.exp(-0.5 * x * x) / np.sqrt(2.0 * np.pi)
    return dy * (0.5 * (1.0 + erf(u)) + x * pdf)


# ---------------------------------------------------------------- layernorm

def layernorm_forward(x, g, b, eps=1e-5):
    mu = x.mean(-1, keepdims=True)
    xc = x - mu
    var = (xc ** 2).mean(-1, keepdims=True)
    rstd = 1.0 / np.sqrt(var + eps)
    xn = xc * rstd
    return xn * g + b, (xn, rstd)


def layernorm_backward(cache, g, dy):
    xn, rstd = cache
    reduce_axes = tuple(range(dy.ndim - 1))
    dg = (dy * xn).sum(reduce_axes)
    db = dy.sum(reduce_axes)
    dxn = dy * g
    dxn = (dxn - dxn.mean(-1, keepdims=True)
           - xn * (dxn * xn).mean(-1, keepdims=True)) * rstd
    return dxn, dg, db


# ---------------------------------------------------------------- attention

def causal_mask(T):
    """Lower-triangular boolean mask (True = keep) as dense array."""
    rows = np.repeat(np.arange(T), np.arange(1, T + 1))
    cols = np.concatenate([np.arange(t + 1) for t in range(T)])
    m = csr_array((np.ones(rows.size, dtype=bool), (rows, cols)), shape=(T, T))
    return m.toarray()


def softmax_(x, axis=-1):
    return np.exp(log_softmax(x, axis=axis))


# ---------------------------------------------------------------- config

class GPTConfig:
    def __init__(self, vocab_size, block_size=128, n_layer=6, n_head=4, n_embd=192):
        self.vocab_size = vocab_size
        self.block_size = block_size
        self.n_layer = n_layer
        self.n_head = n_head
        self.n_embd = n_embd

    def to_dict(self):
        return self.__dict__.copy()

    @classmethod
    def from_dict(cls, d):
        d = dict(d)
        return cls(d["vocab_size"], d["block_size"], d["n_layer"],
                   d["n_head"], d["n_embd"])


# ---------------------------------------------------------------- model

class GPT:
    """GPT-2/3/6-style: pre-LN blocks, multi-head causal attention, GELU MLP,
    tied input/output embeddings."""

    def __init__(self, config: GPTConfig, seed=1337):
        rng = np.random.default_rng(seed)
        cfg = self.config = config
        C, V = cfg.n_embd, cfg.vocab_size
        self.rng = rng
        p = {
            "wte": rng.normal(0, 0.02, (V, C)),
            "wpe": rng.normal(0, 0.01, (cfg.block_size, C)),
            "lnfg": np.ones(C),
            "lnfb": np.zeros(C),
        }
        for l in range(cfg.n_layer):
            t = f"l{l}_"
            p.update({
                t + "ln1g": np.ones(C), t + "ln1b": np.zeros(C),
                t + "wqkv": rng.normal(0, 0.02, (C, 3 * C)) / np.sqrt(C),
                t + "bqkv": np.zeros(3 * C),
                t + "wproj": rng.normal(0, 0.02, (C, C)) / np.sqrt(C),
                t + "bproj": np.zeros(C),
                t + "ln2g": np.ones(C), t + "ln2b": np.zeros(C),
                t + "wfc": rng.normal(0, 0.02, (C, 4 * C)) / np.sqrt(C),
                t + "bfc": np.zeros(4 * C),
                t + "wfproj": rng.normal(0, 0.02, (4 * C, C)) / np.sqrt(2 * C),
                t + "bfproj": np.zeros(C),
            })
        self.p = p
        self.grads = {k: np.zeros_like(v) for k, v in p.items()}

    # -------------------------------------------------- forward
    def forward(self, idx, targets=None):
        cfg = self.config
        B, T = idx.shape
        C, H, hs = cfg.n_embd, cfg.n_head, cfg.n_embd // cfg.n_head
        assert T <= cfg.block_size
        keep = causal_mask(T)
        x = self.p["wte"][idx] + self.p["wpe"][:T]
        caches = {"idx": idx, "keep": keep}
        for l in range(cfg.n_layer):
            t = f"l{l}_"
            a_in, ln1c = layernorm_forward(x, self.p[t + "ln1g"], self.p[t + "ln1b"])
            qkv = a_in @ self.p[t + "wqkv"] + self.p[t + "bqkv"]
            q, k, v = qkv.reshape(B, T, 3, H, hs).transpose(2, 0, 3, 1, 4)
            att = (q @ k.transpose(0, 1, 3, 2)) / np.sqrt(hs)
            att = np.where(keep, att, -1e30)
            prob = softmax_(att)
            ao = (prob @ v).transpose(0, 2, 1, 3).reshape(B, T, C)
            attn_out = ao @ self.p[t + "wproj"] + self.p[t + "bproj"]
            x_mid = x + attn_out
            m_in, ln2c = layernorm_forward(x_mid, self.p[t + "ln2g"], self.p[t + "ln2b"])
            fc = m_in @ self.p[t + "wfc"] + self.p[t + "bfc"]
            gact = gelu(fc)
            mlp_out = gact @ self.p[t + "wfproj"] + self.p[t + "bfproj"]
            x_out = x_mid + mlp_out
            caches[t] = (a_in, ln1c, q, k, v, prob, ao, attn_out,
                         m_in, ln2c, fc, gact, mlp_out, x_mid, x_out, x)
            x = x_out
        f_in, lnfc = layernorm_forward(x, self.p["lnfg"], self.p["lnfb"])
        logits = f_in @ self.p["wte"].T
        caches["final"] = (x, f_in, lnfc)
        caches["logits"] = logits
        loss = None
        if targets is not None:
            lp = log_softmax(logits.reshape(-1, cfg.vocab_size), axis=-1)
            onehot = np.zeros_like(lp)
            np.put_along_axis(onehot, targets.reshape(-1, 1), 1.0, axis=1)
            loss = -xlogy(onehot, np.exp(lp)).sum(-1).mean()
            caches["probs"] = np.exp(lp).reshape(B, T, cfg.vocab_size)
        return loss, caches

    # -------------------------------------------------- backward
    def backward(self, caches, targets):
        cfg = self.config
        B, T = targets.shape
        C, H, hs = cfg.n_embd, cfg.n_head, cfg.n_embd // cfg.n_head
        idx = caches["idx"]
        g = self.grads
        for k in g:
            g[k].fill(0.0)
        probs = caches["probs"]
        dlogits = probs.reshape(-1, cfg.vocab_size).copy()
        dlogits[np.arange(B * T), targets.reshape(-1)] -= 1.0
        dlogits /= (B * T)
        x, f_in, lnfc = caches["final"]
        flat_dl = dlogits.reshape(-1, cfg.vocab_size)
        g["wte"] += flat_dl.T @ f_in.reshape(-1, C)
        d_f_in = flat_dl @ self.p["wte"]
        dx, dlnfg, dlnfb = layernorm_backward(lnfc, self.p["lnfg"], d_f_in.reshape(B, T, C))
        g["lnfg"] += dlnfg
        g["lnfb"] += dlnfb
        keep = caches["keep"]
        for l in reversed(range(cfg.n_layer)):
            t = f"l{l}_"
            (a_in, ln1c, q, k, v, prob, ao, attn_out,
             m_in, ln2c, fc, gact, mlp_out, x_mid, x_out, x_in) = caches[t]
            # x_out = x_mid + mlp_out
            dout = dx  # grad at block output
            # mlp branch
            g[t + "wfproj"] += gact.reshape(-1, 4 * C).T @ dout.reshape(-1, C)
            g[t + "bfproj"] += dout.reshape(-1, C).sum(0)
            d_gact = dout @ self.p[t + "wfproj"].T
            d_fc = gelu_grad(fc, d_gact)
            g[t + "wfc"] += m_in.reshape(-1, C).T @ d_fc.reshape(-1, 4 * C)
            g[t + "bfc"] += d_fc.reshape(-1, 4 * C).sum(0)
            d_m_in, dln2g, dln2b = layernorm_backward(
                ln2c, self.p[t + "ln2g"], d_fc @ self.p[t + "wfc"].T)
            g[t + "ln2g"] += dln2g
            g[t + "ln2b"] += dln2b
            # grad at x_mid: residual (dout) + LN2 path (d_m_in)
            dx_mid = dout + d_m_in
            # attention branch (grad of attn_out = dx_mid)
            g[t + "wproj"] += ao.reshape(-1, C).T @ dx_mid.reshape(-1, C)
            g[t + "bproj"] += dx_mid.reshape(-1, C).sum(0)
            d_ao = dx_mid @ self.p[t + "wproj"].T
            d_ao = d_ao.reshape(B, T, H, hs).transpose(0, 2, 1, 3)  # (B,H,T,hs)
            d_v = prob.transpose(0, 1, 3, 2) @ d_ao
            d_prob = d_ao @ v.transpose(0, 1, 3, 2)
            d_att = prob * (d_prob - (d_prob * prob).sum(-1, keepdims=True))
            d_att *= keep  # masked entries contribute nothing
            d_att /= np.sqrt(hs)
            d_q = d_att @ k
            d_k = d_att.transpose(0, 1, 3, 2) @ q
            dqkv = np.concatenate(
                [h.transpose(0, 2, 1, 3).reshape(B, T, C) for h in (d_q, d_k, d_v)],
                axis=-1).reshape(B * T, 3 * C)
            g[t + "wqkv"] += a_in.reshape(-1, C).T @ dqkv
            g[t + "bqkv"] += dqkv.sum(0)
            d_a_in = dqkv @ self.p[t + "wqkv"].T
            d_pre, dln1g, dln1b = layernorm_backward(
                ln1c, self.p[t + "ln1g"], d_a_in.reshape(B, T, C))
            g[t + "ln1g"] += dln1g
            g[t + "ln1b"] += dln1b
            # grad at block input: residual (dx_mid) + LN1 path
            dx = dx_mid + d_pre
        # embeddings (tied wte already has output grad; add input grad)
        np.add.at(g["wte"], idx, dx)
        np.add.at(g["wpe"], np.arange(T), dx.sum(0))
        return g

    # -------------------------------------------------- generation
    def generate(self, idx, max_new_tokens=200, temperature=0.8,
                 top_k=None, top_p=None):
        cfg = self.config
        out = idx[0].tolist()
        for _ in range(max_new_tokens):
            ctx = np.array([out[-cfg.block_size:]])
            loss, caches = self.forward(ctx)
            logits = caches["logits"][0, -1]
            nid = self._sample(logits, temperature, top_k, top_p)
            out.append(nid)
        return out

    def _sample(self, logits, temperature=0.8, top_k=None, top_p=None):
        lp = log_softmax(logits / max(temperature, 1e-5))
        if top_k is not None:
            kth = np.partition(lp, -top_k)[-top_k]
            lp[lp < kth] = -1e30
        if top_p is not None:
            order = np.argsort(lp)[::-1]
            cum = np.cumsum(np.exp(lp[order]))
            lp[order[np.searchsorted(cum, top_p) + 1:]] = -1e30
        pr = np.exp(lp)
        pr = pr / pr.sum()
        return int(self.rng.choice(len(pr), p=pr))

    # -------------------------------------------------- persistence
    def save(self, path):
        np.savez(path, config=np.array(self.config.to_dict(), dtype=object),
                 **{f"p/{k}": v for k, v in self.p.items()})

    @classmethod
    def from_checkpoint(cls, path):
        blob = np.load(path, allow_pickle=True)
        config = GPTConfig.from_dict(blob["config"].item())
        model = cls(config)
        for k in model.p:
            model.p[k] = blob[f"p/{k}"]
        return model
