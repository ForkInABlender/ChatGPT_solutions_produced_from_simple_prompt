# Dylan Kenneth Eliot & Kiro-dev

"""Central configuration - no CLI flags anywhere in this package."""

import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

CORPUS_PATH = os.path.join(ROOT, "corpus.txt")
CKPT_DIR = os.path.join(ROOT, "ckpt")
CKPT_PATH = os.path.join(CKPT_DIR, "gpt6.npz")
BEST_PATH = os.path.join(CKPT_DIR, "gpt6_best.npz")
TOK_PATH = os.path.join(CKPT_DIR, "tokenizer.json")

# ---- model (closest practical GPT-6-family layout: pre-LN decoder-only
# ---- transformer, multi-head causal attention, GELU MLP, tied embeddings)
VOCAB_SIZE = 512
BLOCK_SIZE = 128
N_LAYER = 4
N_HEAD = 4
N_EMBD = 192

# ---- training
STEPS = 1500
BATCH_SIZE = 8
LR = 4e-3
EVAL_EVERY = 100

# ---- sampling defaults
TEMPERATURE = 0.8
TOP_K = 40
TOP_P = 0.9
MAX_NEW_TOKENS = 200
