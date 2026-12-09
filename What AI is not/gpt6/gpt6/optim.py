# Dylan Kenneth Eliot & Kiro-dev

"""AdamW optimizer, pure numpy."""

import numpy as np


class AdamW:
    def __init__(self, params, lr=3e-4, betas=(0.9, 0.95), eps=1e-8,
                 weight_decay=0.01, clip=1.0):
        self.params = params
        self.lr, self.b1, self.b2, self.eps = lr, betas[0], betas[1], eps
        self.wd = weight_decay
        self.clip = clip
        self.m = {k: np.zeros_like(v) for k, v in params.items()}
        self.v = {k: np.zeros_like(v) for k, v in params.items()}
        self.t = 0

    def step(self, grads):
        # global grad-norm clip
        total = np.sqrt(sum(float((grads[k] ** 2).sum()) for k in grads))
        scale = self.clip / max(total, self.clip)
        self.t += 1
        bc1 = 1 - self.b1 ** self.t
        bc2 = 1 - self.b2 ** self.t
        for k, p in self.params.items():
            gk = grads[k] * scale
            if not np.isfinite(gk).all():
                gk = np.nan_to_num(gk, nan=0.0, posinf=0.0, neginf=0.0)
            self.m[k] = self.b1 * self.m[k] + (1 - self.b1) * gk
            self.v[k] = self.b2 * self.v[k] + (1 - self.b2) * gk * gk
            mh = self.m[k] / bc1
            vh = self.v[k] / bc2
            # no weight decay on norms/biases
            decay = 0.0 if (k.endswith("g") or k.endswith("b")
                            or k in ("wte", "wpe")) else self.wd
            p -= self.lr * (mh / (np.sqrt(vh) + self.eps) + decay * p)
