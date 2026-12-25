from collections import defaultdict

import numpy as np
import pandas as pd
import plotly.express as px

from .bench import bench_rearr_full, read_edit, read_ref
from .draw import plotly_template
from .random import generate_edit, generate_ref


def generate_complexity_ref(cfg: dict) -> None:
    rng = np.random.default_rng(cfg["seed"])

    for mode in cfg["modes"]:
        for ref_len in cfg["ref_lens"]:
            rstart = int(ref_len * (0.5 - cfg["query_ratio"] / 2))
            rend = int(ref_len * (0.5 + cfg["query_ratio"] / 2))

            ref_df = generate_ref(
                ref1len=ref_len,
                ref2len=ref_len,
                cut1=rend,
                cut2=rstart,
                mode=mode,
                ref_num=cfg["ref_num"],
                rng=rng,
            )

            (cfg["output_dir"] / "ref").mkdir(exist_ok=True, parents=True)
            ref_df.to_csv(
                cfg["output_dir"] / "ref" / f"{mode}_{ref_len}.csv",
                index=False,
            )


def generate_complexity_edit(cfg: dict) -> None:
    rng = np.random.default_rng(cfg["seed"])

    for mode in cfg["modes"]:
        for ref_len in cfg["ref_lens"]:
            rstart = int(ref_len * (0.5 - cfg["query_ratio"] / 2))
            rend = int(ref_len * (0.5 + cfg["query_ratio"] / 2))

            ref_df = pd.read_csv(
                cfg["output_dir"] / "ref" / f"{mode}_{ref_len}.csv", header=0
            )

            for error_rate in cfg["error_rates"]:
                edit_dfs = []
                for i, ref1, ref2 in ref_df[["ref1", "ref2"]].itertuples():
                    edit_df = generate_edit(
                        ref1=ref1,
                        ref2=ref2,
                        rstart1=rstart,
                        rend1=rend,
                        rstart2=rstart,
                        rend2=rend,
                        error_rate=error_rate,
                        query_per_ref=cfg["query_per_ref"],
                        max_align_pos_shift_ratio=cfg["max_align_pos_shift_ratio"],
                        max_random_insertion_length=cfg["max_random_insertion_length"],
                        rng=rng,
                    )
                    edit_df = edit_df.assign(ref_id=i)
                    edit_dfs.append(edit_df)

                (cfg["output_dir"] / "edit").mkdir(exist_ok=True, parents=True)
                pd.concat(edit_dfs, ignore_index=True).to_csv(
                    cfg["output_dir"] / "edit" / f"{mode}_{ref_len}_{error_rate}.csv",
                    index=False,
                )


def bench_complexity_rearr(cfg: dict) -> None:
    (cfg["output_dir"] / "predict").mkdir(exist_ok=True, parents=True)
    with open(cfg["output_dir"] / "bench.csv", "w") as fd:
        fd.write(
            "mode,ref_len,error_rate,total_time,preprocess_time,align_time,DP_time,backtrack_time,wall_time,memory\n"
        )
        fd.flush()
        for mode in cfg["modes"]:
            for ref_len in cfg["ref_lens"]:
                for error_rate in cfg["error_rates"]:
                    print(mode, ref_len, error_rate)
                    (
                        total_time,
                        preprocess_time,
                        align_time,
                        DP_time,
                        backtrack_time,
                        wall_time,
                        memory,
                    ) = bench_rearr_full(
                        ref_df=read_ref(
                            ref_file=cfg["output_dir"]
                            / "ref"
                            / f"{mode}_{ref_len}.csv",
                            query_ratio=cfg["query_ratio"],
                        ),
                        edit_df=read_edit(
                            edit_file=cfg["output_dir"]
                            / "edit"
                            / f"{mode}_{ref_len}_{error_rate}.csv"
                        ),
                        predict_file=cfg["output_dir"]
                        / "predict"
                        / f"{mode}_{ref_len}_{error_rate}.predict",
                    )
                    fd.write(
                        f"{mode},{ref_len},{error_rate},{total_time},{preprocess_time},{align_time},{DP_time},{backtrack_time},{wall_time},{memory}\n"
                    )
                    fd.flush()


def draw_complexity_rearr(cfg: dict) -> None:
    (cfg["output_dir"] / "draw").mkdir(exist_ok=True, parents=True)
    df = pd.read_csv(cfg["output_dir"] / "bench.csv", header=0)
    template = plotly_template()

    exp_min_y_dict = defaultdict(lambda: float("inf"))
    exp_max_y_dict = defaultdict(lambda: float("-inf"))
    for mode in cfg["modes"]:
        df_slice = df.query("mode == @mode").reset_index(drop=True)
        for y in [
            "total_time",
            "preprocess_time",
            "align_time",
            "DP_time",
            "backtrack_time",
        ]:
            exp_min_y = np.floor(np.log2(df_slice[y].min()))
            exp_max_y = np.ceil(np.log2(df_slice[y].max()))
            exp_min_y_dict[y] = np.minimum(exp_min_y_dict[y], exp_min_y)
            exp_max_y_dict[y] = np.maximum(exp_max_y_dict[y], exp_max_y)

    for mode in cfg["modes"]:
        df_slice = df.query("mode == @mode").reset_index(drop=True)
        for y in [
            "total_time",
            "preprocess_time",
            "align_time",
            "DP_time",
            "backtrack_time",
        ]:
            exp_min_y = exp_min_y_dict[y]
            exp_max_y = exp_max_y_dict[y]

            fig = px.line(
                df_slice,
                x="ref_len",
                y=y,
                color="error_rate",
                labels={
                    "ref_len": "sequence length",
                    y: "time (s)",
                    "error_rate": "error rate",
                },
                log_x=True,
                log_y=True,
                range_x=[cfg["ref_lens"][0], cfg["ref_lens"][-1]],
                range_y=[2**exp_min_y, 2**exp_max_y],
                template=template,
            )
            fig.update_xaxes(
                title_standoff=10,
                tickvals=cfg["ref_lens"],
                ticktext=[
                    f"2<sup>{np.round(np.log2(ref_len)).astype(int)}</sup>"
                    for ref_len in cfg["ref_lens"]
                ],
            )
            fig.update_yaxes(
                scaleanchor="x",
                scaleratio=1,
                tickvals=2 ** np.arange(exp_min_y, exp_max_y + 1),
                ticktext=[
                    f"2<sup>{expo}</sup>"
                    for expo in range(exp_min_y.astype(int), exp_max_y.astype(int) + 1)
                ],
            )
            width = 800
            height = 220 + (exp_max_y - exp_min_y) * 60
            fig.update_traces(line={"width": 0.5})
            fig.update_layout(
                width=width,
                height=height,
                margin={
                    "t": 20,
                    "b": 80,
                },
            )
            fig.write_image(cfg["output_dir"] / "draw" / f"{mode}_{y}.pdf")
