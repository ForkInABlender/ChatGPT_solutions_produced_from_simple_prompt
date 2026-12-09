# Dylan Kenneth Eliot & Kiro-dev

"""Byte-level BPE tokenizer, pure numpy."""

import json
import os
from collections import Counter

SPACE_BYTES = b" \n\t"


def _merge_once(ids, a, b, new_id):
    out = []
    j = 0
    while j < len(ids):
        if j < len(ids) - 1 and ids[j] == a and ids[j + 1] == b:
            out.append(new_id)
            j += 2
        else:
            out.append(ids[j])
            j += 1
    return out


class BPETokenizer:
    """Byte-level BPE. Base vocabulary is bytes 0-255; merges are learned
    from the corpus. A merge joins two adjacent token ids into a new id."""

    def __init__(self, vocab_size=512):
        assert vocab_size >= 256
        self.vocab_size = vocab_size
        self.merges = []  # list of ((a, b), new_id)
        self.vocab = [bytes([i]) for i in range(256)]

    # ---------------- training ----------------
    def train(self, text, verbose=False):
        chunk = text.encode("utf-8", errors="replace")
        # segment into whitespace-terminated words (whitespace belongs to word)
        words = []
        cur = bytearray()
        for b in chunk:
            cur.append(b)
            if b in SPACE_BYTES:
                words.append(bytes(cur))
                cur = bytearray()
        if cur:
            words.append(bytes(cur))

        word_ids = [list(w) for w in words]
        next_id = 256
        while next_id < self.vocab_size and len(self.merges) < self.vocab_size - 256:
            freq = Counter()
            for ids in word_ids:
                if len(ids) < 2:
                    continue
                for p in zip(ids[:-1], ids[1:]):
                    freq[p] += 1
            if not freq:
                break
            best = max(freq, key=freq.get)
            if freq[best] < 2:
                break
            self.merges.append((best, next_id))
            self.vocab.append(self.vocab[best[0]] + self.vocab[best[1]])
            word_ids = [_merge_once(ids, best[0], best[1], next_id) for ids in word_ids]
            if verbose and (next_id % 64 == 0):
                print(f"  merge {next_id}: {best} (freq {freq[best]})")
            next_id += 1
        return self

    # ---------------- encode / decode ----------------
    def encode(self, text):
        out = []
        cur = bytearray()
        data = text.encode("utf-8", errors="replace")
        i = 0
        while i < len(data):
            cur.append(data[i])
            if data[i] in SPACE_BYTES:
                out.extend(self._encode_chunk(bytes(cur)))
                cur = bytearray()
            i += 1
        if cur:
            out.extend(self._encode_chunk(bytes(cur)))
        return out

    def _encode_chunk(self, chunk_bytes):
        ids = list(chunk_bytes)
        for (a, b), new_id in self.merges:
            if len(ids) < 2:
                break
            ids = _merge_once(ids, a, b, new_id)
        return ids

    def decode(self, ids):
        return b"".join(self.vocab[i] for i in ids).decode("utf-8", errors="replace")

    # ---------------- persistence ----------------
    def save(self, path):
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        data = {
            "vocab_size": self.vocab_size,
            "vocab_b64": [list(b) for b in self.vocab],
            "merges": [[a, b, n] for (a, b), n in self.merges],
        }
        with open(path, "w") as f:
            json.dump(data, f)

    @classmethod
    def load(cls, path):
        with open(path) as f:
            data = json.load(f)
        tok = cls(vocab_size=data["vocab_size"])
        tok.vocab = [bytes(x) for x in data["vocab_b64"]]
        tok.merges = [((a, b), n) for a, b, n in data["merges"]]
        while len(tok.vocab) < 256 + len(tok.merges):
            tok.vocab.append(b"")
        return tok
