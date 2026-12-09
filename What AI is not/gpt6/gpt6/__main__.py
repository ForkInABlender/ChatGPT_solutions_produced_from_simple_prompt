# Dylan Kenneth Eliot & Kiro-dev

"""One command, no flags: python3 -m gpt6

Extracts the conversation corpus if needed, trains if no checkpoint
exists, then opens an interactive chat.
"""

import os

from . import config as cfg


def main():
    if not os.path.exists(cfg.CKPT_PATH):
        from .train import train
        train()
    from .generate import chat
    chat()


if __name__ == "__main__":
    main()
