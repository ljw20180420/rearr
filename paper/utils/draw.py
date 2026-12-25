import pandas as pd
import plotly.express as px
import plotly.graph_objects as go


def plotly_template() -> go.layout.Template:
    return go.layout.Template(
        layout=go.Layout(
            width=800,
            height=500,
            font={
                "size": 20,
                "color": "black",
            },
            legend={"tracegroupgap": 0},
            xaxis={
                "ticks": "outside",
                "ticklen": 5,
                "tickcolor": "black",
                "exponentformat": "power",
                "dtick": 1,
                "automargin": True,
            },
            yaxis={
                "zerolinecolor": "black",
                "zerolinewidth": 1,
                "zeroline": False,
                "ticks": "outside",
                "ticklen": 5,
                "tickcolor": "black",
                "exponentformat": "power",
                "dtick": 1,
                "automargin": True,
            },
            margin={
                "t": 5,
                "b": 195,
            },
        )
    )


def draw_sim_time_memory_benchmark(cfg) -> None:
    color_dict = {
        0.01: "red",
        0.02: "green",
        0.03: "blue",
        0.04: "purple",
        0.05: "black",
    }
    symbol_dict = {
        0.01: "circle-open",
        0.02: "square-open",
        0.03: "diamond-open",
        0.04: "cross-thin-open",
        0.05: "x-thin-open",
    }
    df = pd.concat(
        [
            pd.read_csv(cfg["output_dir"] / lib / "bench.csv", header=0).assign(lib=lib)
            for lib in cfg["libs"]
        ],
        ignore_index=True,
    )
    offsets = [
        (cfg["scattergap"] - 1) / 2
        + (ri + 0.5) / len(cfg["ref_lens"]) * (1 - cfg["scattergap"])
        for ri in range(len(cfg["ref_lens"]))
    ]
    for target in ["wall_time", "memory"]:
        if target == "wall_time":
            draw_dir = cfg["output_dir"] / "draw" / "time"
        else:
            draw_dir = cfg["output_dir"] / "draw" / "memory"
        draw_dir.mkdir(exist_ok=True, parents=True)
        for mode in cfg["modes"]:
            fig = go.Figure()
            for ri, ref_len in enumerate(cfg["ref_lens"]):
                for error_rate in cfg["error_rates"]:
                    df_slice = df.query(
                        "mode == @mode and ref_len == @ref_len and error_rate == @error_rate"
                    ).reset_index(drop=True)

                    fig = fig.add_trace(
                        go.Scatter(
                            x=df_slice["lib"],
                            y=df_slice[target],
                            offsetgroup=ref_len,
                            mode="markers",
                            marker={
                                "symbol": symbol_dict[error_rate],
                                "color": color_dict[error_rate],
                                "size": cfg["marker_size"],
                                "line": {"width": 0.5},
                            },
                            name=error_rate,
                            legendgroup=error_rate,
                            showlegend=ref_len == cfg["ref_lens"][0],
                        )
                    )
                for x in range(len(cfg["libs"])):
                    fig.add_annotation(
                        x=x + offsets[ri],
                        y=0,
                        text=ref_len,
                        showarrow=False,
                        textangle=90,
                        xanchor="center",
                        yanchor="top",
                        font={
                            "size": cfg["annotation_size"],
                        },
                    )

            fig.update_xaxes(
                type="category",
                categoryorder="array",
                categoryarray=list(cfg["libs"].keys()),
                tickangle=cfg["x_tickangle"],
            )
            fig.update_layout(
                scattermode="group",
                scattergap=cfg["scattergap"],
                legend_title_text="error rate",
                xaxis_title="package",
                yaxis_title="time (s)" if target == "wall_time" else "memory (kB)",
                template=plotly_template(),
            )
            fig.write_image(draw_dir / f"{mode}.pdf")


def draw_sim_accuracy_benchmark(cfg) -> None:
    error_name_dict = {
        "rpos1_d": "reference upstream",
        "rpos2_d": "reference downstream",
        "qpos1_d": "query upstream",
        "qpos2_d": "query downstream",
    }
    color_dict = {
        "rpos1_d": "red",
        "rpos2_d": "green",
        "qpos1_d": "blue",
        "qpos2_d": "purple",
    }
    (cfg["output_dir"] / "draw" / "accuracy").mkdir(exist_ok=True, parents=True)
    for mode in cfg["modes"]:
        for ref_len in cfg["ref_lens"]:
            for error_rate in cfg["error_rates"]:
                df = (
                    pd
                    .concat(
                        [
                            pd.read_csv(
                                cfg["output_dir"]
                                / lib
                                / "fillin"
                                / f"{mode}_{ref_len}_{error_rate}.csv",
                                header=0,
                            ).assign(lib=lib)
                            for lib in cfg["libs"]
                        ],
                        ignore_index=True,
                    )
                    .groupby("lib", as_index=False)
                    .agg(
                        rpos1_d_mean=pd.NamedAgg(
                            column="rpos1_d",
                            aggfunc="mean",
                        ),
                        rpos1_d_sem=pd.NamedAgg(
                            column="rpos1_d",
                            aggfunc="sem",
                        ),
                        rpos2_d_mean=pd.NamedAgg(
                            column="rpos2_d",
                            aggfunc="mean",
                        ),
                        rpos2_d_sem=pd.NamedAgg(
                            column="rpos2_d",
                            aggfunc="sem",
                        ),
                        qpos1_d_mean=pd.NamedAgg(
                            column="qpos1_d",
                            aggfunc="mean",
                        ),
                        qpos1_d_sem=pd.NamedAgg(
                            column="qpos1_d",
                            aggfunc="sem",
                        ),
                        qpos2_d_mean=pd.NamedAgg(
                            column="qpos2_d",
                            aggfunc="mean",
                        ),
                        qpos2_d_sem=pd.NamedAgg(
                            column="qpos2_d",
                            aggfunc="sem",
                        ),
                    )
                )
                fig = go.Figure()
                for target in ["rpos1_d", "rpos2_d", "qpos1_d", "qpos2_d"]:
                    fig = fig.add_trace(
                        go.Scatter(
                            x=df["lib"],
                            y=df[f"{target}_mean"],
                            offsetgroup=target,
                            mode="markers",
                            marker={
                                "color": color_dict[target],
                            },
                            name=error_name_dict[target],
                            error_y={
                                "type": "data",
                                "array": df[f"{target}_sem"],
                                "visible": True,
                            },
                        ),
                    )

                fig.update_xaxes(
                    type="category",
                    categoryorder="array",
                    categoryarray=list(cfg["libs"].keys()),
                    tickangle=cfg["x_tickangle"],
                )
                fig.update_layout(
                    scattermode="group",
                    scattergap=cfg["scattergap"],
                    legend_title_text="junction error type",
                    xaxis_title="package",
                    yaxis_title="error (bp)",
                    template=plotly_template(),
                )
                fig.write_image(
                    cfg["output_dir"]
                    / "draw"
                    / "accuracy"
                    / f"{mode}_{ref_len}_{error_rate}.pdf"
                )


def draw_sim_accuracy_benchmark_agg(cfg) -> None:
    color_dict = {
        0.01: "red",
        0.02: "green",
        0.03: "blue",
        0.04: "purple",
        0.05: "black",
    }
    symbol_dict = {
        0.01: "circle-open",
        0.02: "square-open",
        0.03: "diamond-open",
        0.04: "cross-thin-open",
        0.05: "x-thin-open",
    }
    offsets = [
        (cfg["scattergap"] - 1) / 2
        + (ri + 0.5) / len(cfg["ref_lens"]) * (1 - cfg["scattergap"])
        for ri in range(len(cfg["ref_lens"]))
    ]
    (cfg["output_dir"] / "draw" / "accuracy_agg").mkdir(exist_ok=True, parents=True)
    for mode in cfg["modes"]:
        df = (
            pd
            .concat(
                [
                    pd.read_csv(
                        cfg["output_dir"]
                        / lib
                        / "fillin"
                        / f"{mode}_{ref_len}_{error_rate}.csv",
                        header=0,
                    ).assign(lib=lib, ref_len=ref_len, error_rate=error_rate)
                    for lib in cfg["libs"]
                    for ref_len in cfg["ref_lens"]
                    for error_rate in cfg["error_rates"]
                ],
                ignore_index=True,
            )
            .groupby(["lib", "ref_len", "error_rate"], as_index=False)
            .agg(
                rpos1_d_mean=pd.NamedAgg(
                    column="rpos1_d",
                    aggfunc="mean",
                ),
                rpos2_d_mean=pd.NamedAgg(
                    column="rpos2_d",
                    aggfunc="mean",
                ),
                qpos1_d_mean=pd.NamedAgg(
                    column="qpos1_d",
                    aggfunc="mean",
                ),
                qpos2_d_mean=pd.NamedAgg(
                    column="qpos2_d",
                    aggfunc="mean",
                ),
            )
            .assign(
                error=lambda df: df[
                    ["rpos1_d_mean", "rpos2_d_mean", "qpos1_d_mean", "qpos2_d_mean"]
                ].mean(axis=1)
            )
        )
        fig = go.Figure()
        for ri, ref_len in enumerate(cfg["ref_lens"]):
            for error_rate in cfg["error_rates"]:
                df_slice = df.query(
                    "ref_len == @ref_len and error_rate == @error_rate"
                ).reset_index(drop=True)

                fig = fig.add_trace(
                    go.Scatter(
                        x=df_slice["lib"],
                        y=df_slice["error"],
                        offsetgroup=ref_len,
                        mode="markers",
                        marker={
                            "symbol": symbol_dict[error_rate],
                            "color": color_dict[error_rate],
                            "size": cfg["marker_size"],
                            "line": {"width": 0.5},
                        },
                        name=error_rate,
                        legendgroup=error_rate,
                        showlegend=ref_len == cfg["ref_lens"][0],
                    )
                )
            for x in range(len(cfg["libs"])):
                fig.add_annotation(
                    x=x + offsets[ri],
                    y=0,
                    text=ref_len,
                    showarrow=False,
                    textangle=90,
                    xanchor="center",
                    yanchor="top",
                    font={
                        "size": cfg["annotation_size"],
                    },
                )

        fig.update_xaxes(
            type="category",
            categoryorder="array",
            categoryarray=list(cfg["libs"].keys()),
            tickangle=cfg["x_tickangle"],
        )
        fig.update_layout(
            scattermode="group",
            scattergap=cfg["scattergap"],
            legend_title_text="error rate",
            xaxis_title="package",
            yaxis_title="mean error (bp)",
            template=plotly_template(),
        )
        fig.write_image(cfg["output_dir"] / "draw" / "accuracy_agg" / f"{mode}.pdf")


def draw_real_time_memory_benchmark(cfg: dict):
    df = (
        pd
        .concat(
            [
                pd.read_csv(cfg["output_dir"] / lib / "bench.csv", header=0).assign(
                    lib=lib
                )
                for lib in cfg["libs"]
            ],
            ignore_index=True,
        )
        .groupby(["lib", "mode"], as_index=False)
        .agg(
            wall_time_mean=pd.NamedAgg(column="wall_time", aggfunc="mean"),
            wall_time_sem=pd.NamedAgg(column="wall_time", aggfunc="sem"),
            memory_mean=pd.NamedAgg(column="memory", aggfunc="mean"),
            memory_sem=pd.NamedAgg(column="memory", aggfunc="sem"),
        )
    )
    for mode in cfg["modes"]:
        df_mode = df.query("mode == @mode").reset_index(drop=True)
        for target in ["wall_time", "memory"]:
            if target == "wall_time":
                draw_dir = cfg["output_dir"] / "draw" / "time"
            else:
                draw_dir = cfg["output_dir"] / "draw" / "memory"
            draw_dir.mkdir(exist_ok=True, parents=True)
            fig = px.scatter(
                df_mode,
                x="lib",
                y=f"{target}_mean",
                error_y=f"{target}_sem",
                color_discrete_sequence=["black"],
            )
            fig.update_xaxes(
                type="category",
                categoryorder="array",
                categoryarray=list(cfg["libs"].keys()),
                tickangle=cfg["x_tickangle"],
            )
            fig.update_layout(
                xaxis_title="package",
                yaxis_title="time (s)" if target == "wall_time" else "memory (kB)",
                template=plotly_template(),
            )
            fig.write_image(draw_dir / f"{mode}.pdf")
