# How is tokenizer.json created?

gpt6/gpt6/ckpt/tokenizer.json is created inside train() in gpt6/train.py, the first time training runs:

1. Corpus — train() calls ensure_corpus(), which runs gpt6/extract.py (as main()) if corpus.txt doesn't
exist. That script reads every ~/.kiro/sessions/cli/*.jsonl transcript, pulls all text with no filtering (
user prompts, assistant messages, thinking blocks that aren't redacted, tool purposes, commands, file
contents, stdout/stderr), and writes the joined dialogue to /root/gpt6/corpus.txt.

2. Tokenizer training — back in train(), if ckpt/tokenizer.json is absent, it builds
BPETokenizer(vocab_size=512) (from gpt6/tokenizer.py) and calls tok.train(corpus):
   - The corpus is encoded as raw bytes; every byte 0–255 is automatically a base token.
   - The text is segmented into whitespace-terminated words, each stored as a list of token ids (starting
as individual bytes).
   - Repeatedly: count every adjacent token pair across all words, take the most frequent pair (minimum
count 2), assign it the next free id (256, 257, ...), append the merged byte string to the vocab, and
rewrite every word applying that merge. This is classic BPE, run until 512 vocab entries or no pair
appears twice.
   - This is how frequent sequences like numpy, scipy, pybrain3, Assistant: become single tokens.

3. Save — tok.save(cfg.TOK_PATH) (path defined in gpt6/config.py as ckpt/tokenizer.json) dumps JSON with
three fields:
   - vocab_size: 512
   - vocab_b64: the 512 vocab entries as byte lists
   - merges: [a, b, new_id] triples, i.e. the ordered merge rules. BPETokenizer.load() reconstructs the
exact tokenizer from these (merges must be replayed in order during encode, which is why order is
preserved).

It's never regenerated on later runs — once it exists, train() loads it, so token ids stay stable across
all future checkpoints.

# How are the *.npz model checkpoint files created?

The two .npz files are written by GPT.save() in gpt6/gpt6/model.py, called from the training loop in
gpt6/train.py:

When they're written — every cfg.EVAL_EVERY steps (100) and once at the end of the run, two checkpoints
are candidates:                                                                                           
- ckpt/gpt6.npz — always overwritten at every checkpoint interval and at the final step. It's the "latest"
state.
- ckpt/gpt6_best.npz — only written when the current batch loss is the lowest seen so far (tracked in the
best variable). It's the "best" state.

What's inside — save() calls np.savez with:

- config — the GPTConfig dict (vocab_size, block_size, n_layer, n_head, n_embd) stored as a single pickled
object array. This lets GPT.from_checkpoint() reconstruct the exact architecture before loading weights.
- One array per parameter, keyed p/<name> — the whole model is a flat dict self.p of about 50 arrays:
  - p/wte (512×192 token embedding, tied with the output layer), p/wpe (128×192 positional embedding)
  - p/lnfg, p/lnfb — final LayerNorm
  - Per layer l0_ … l3_: ln1g/ln1b (pre-attention norm), wqkv (192×576 fused Q,K,V projection) + bqkv,
wproj/bproj (attention output), ln2g/ln2b, wfc/bfc (192→768 MLP up), wfproj/bfproj (768→192 MLP down)

Resume path — when you train again and ckpt/gpt6.npz exists, train() calls GPT.from_checkpoint() to load
those arrays back in place of fresh init (weights continue; optimizer state and the cosine LR schedule
restart from scratch). generate.py's load() picks gpt6_best.npz if it exists, else gpt6.npz.
