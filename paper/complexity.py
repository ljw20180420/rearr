#!/usr/bin/env python

from paper.utils import complexity, config

if __name__ == "__main__":
    cfg = config.complexity_config()

    # complexity.generate_complexity_ref(cfg)
    # complexity.generate_complexity_edit(cfg)
    # complexity.bench_complexity_rearr(cfg)
    complexity.draw_complexity_rearr(cfg)
