# Dylan Kenneth Eliot & Kiro-dev

"""Training - no flags, configured by gpt6.config."""

import os
import time

import numpy as np

from . import config as cfg
from .model import GPT, GPTConfig
from .tokenizer import BPETokenizer
from .optim import AdamW


def get_batch(data, block_size, batch_size, rng):
    ix = rng.integers(0, len(data) - block_size - 1, size=batch_size)
    x = np.stack([data[i:i + block_size] for i in ix])
    y = np.stack([data[i + 1:i + block_size + 1] for i in ix])
    return x, y


def ensure_corpus():
    if not os.path.exists(cfg.CORPUS_PATH):
        from .extract import main as extract_main
        extract_main()
    with open(cfg.CORPUS_PATH, encoding="utf-8", errors="replace") as f:
        return f.read()


def train(corpus=None, verbose=True):
    os.makedirs(cfg.CKPT_DIR, exist_ok=True)
    corpus = corpus if corpus is not None else ensure_corpus()
    if os.path.exists(cfg.TOK_PATH):
        tok = BPETokenizer.load(cfg.TOK_PATH)
    else:
        if verbose:
            print(f"[train] learning BPE tokenizer (vocab {cfg.VOCAB_SIZE})...")
        tok = BPETokenizer(cfg.VOCAB_SIZE)
        tok.train(corpus)
        tok.save(cfg.TOK_PATH)
    data = np.array(tok.encode(corpus), dtype=np.int64)
    config = GPTConfig(tok.vocab_size, cfg.BLOCK_SIZE, cfg.N_LAYER,
                       cfg.N_HEAD, cfg.N_EMBD)
    if os.path.exists(cfg.CKPT_PATH):
        model = GPT.from_checkpoint(cfg.CKPT_PATH)
        if verbose:
            print("[train] resuming from checkpoint")
    else:
        model = GPT(config)
    if verbose:
        n_params = sum(v.size for v in model.p.values())
        print(f"[train] {len(data):,} tokens | {n_params:,} parameters")
    opt = AdamW(model.p, lr=cfg.LR)
    rng = np.random.default_rng(0)
    t0 = time.time()
    best = float("inf")
    for step in range(1, cfg.STEPS + 1):
        opt.lr = 0.1 * cfg.LR + 0.9 * cfg.LR * 0.5 * (
            1 + np.cos(np.pi * (step - 1) / max(cfg.STEPS - 1, 1)))
        x, y = get_batch(data, config.block_size, cfg.BATCH_SIZE, rng)
        loss, caches = model.forward(x, y)
        model.backward(caches, y)
        opt.step(model.grads)
        if verbose and step % 50 == 0:
            print(f"[train] step {step:5d} | loss {loss:.4f} | "
                  f"{time.time() - t0:7.1f}s")
        if step % cfg.EVAL_EVERY == 0 or step == cfg.STEPS:
            model.save(cfg.CKPT_PATH)
            if loss < best:
                best = loss
                model.save(cfg.BEST_PATH)
    model.save(cfg.CKPT_PATH)
    if verbose:
        print(f"[train] done | best loss {best:.4f} | saved {cfg.CKPT_PATH}")
    return model, tok
