#!/usr/bin/env python

import os
import pathlib

from paper.utils import config, draw, sim

if __name__ == "__main__":
    os.chdir(pathlib.Path(__file__).resolve().parent.parent)
    cfg = config.sim_config()

    # sim.generate_sim_ref(cfg)
    # sim.generate_sim_edit(cfg)
    # for lib in cfg["libs"]:
    #     sim.bench_sim(cfg, lib=lib)
    # for lib in cfg["libs"]:
    #     sim.select_sim(cfg, lib=lib)
    # sim.fillin_sim(cfg)

    draw.draw_sim_time_memory_benchmark(cfg=cfg)
    draw.draw_sim_accuracy_benchmark_agg(cfg=cfg)
    draw.draw_sim_accuracy_benchmark(cfg=cfg)
