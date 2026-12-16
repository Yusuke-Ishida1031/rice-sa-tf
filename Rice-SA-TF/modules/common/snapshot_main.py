"""创建/校验 baseline 快照。

用法：
    python -m modules.common.snapshot_main --tag v2_baseline
    python -m modules.common.snapshot_main --tag v2_baseline --action verify
"""
from __future__ import annotations

import argparse
import logging

from modules.common import config as cfgmod
from modules.common.snapshot import snapshot, verify


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--tag", required=True)
    parser.add_argument("--action", choices=["snapshot", "verify"], default="snapshot")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    cfg = cfgmod.load_config(args.config)
    logger = logging.getLogger("snapshot")
    if args.action == "verify":
        verify(cfg, args.tag, logger=logger)
    else:
        snapshot(cfg, args.tag, logger=logger)


if __name__ == "__main__":
    main()
