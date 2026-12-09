# Dylan Kenneth Eliot & Kiro-dev

"""Generation + interactive chat - no flags, configured by gpt6.config."""

import os

import numpy as np

from . import config as cfg
from .model import GPT
from .tokenizer import BPETokenizer


def load():
    tok = BPETokenizer.load(cfg.TOK_PATH)
    model = GPT.from_checkpoint(cfg.BEST_PATH if os.path.exists(cfg.BEST_PATH)
                                else cfg.CKPT_PATH)
    return model, tok


def reply(model, tok, prompt, max_tokens=None):
    ids = tok.encode(prompt)
    ctx = np.array([ids], dtype=np.int64)
    out = model.generate(
        ctx,
        max_new_tokens=max_tokens or cfg.MAX_NEW_TOKENS,
        temperature=cfg.TEMPERATURE,
        top_k=cfg.TOP_K,
        top_p=cfg.TOP_P,
    )
    return tok.decode(out[len(ids):])


def chat():
    model, tok = load()
    history = ""
    print("gpt6 chat ready. empty line quits, 'reset' clears history.")
    while True:
        try:
            line = input("You> ").strip()
        except EOFError:
            break
        if not line:
            break
        if line == "reset":
            history = ""
            print("(history cleared)")
            continue
        history += f"User: {line}\n\nAssistant:"
        out = reply(model, tok, history)
        print("GPT6> " + out)
        history += out + "\n\n"
