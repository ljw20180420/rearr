import pandas as pd

from .bench import get_bench_func


def bench_real(cfg: dict, lib: str):
    (cfg["output_dir"] / lib).mkdir(exist_ok=True, parents=True)
    with open(cfg["output_dir"] / lib / "bench.csv", "w") as fd:
        fd.write("data_name,mode,fq_file,wall_time,memory\n")
        fd.flush()
        for data_name, data_cfg in cfg["datasets"].items():
            fq2ref = pd.read_csv(
                data_cfg["fq2ref"], sep="\t", names=["fq_file", "ref_file"]
            )
            for mode in cfg["modes"]:
                if mode == "single":
                    fq2ref_mode = fq2ref.query(
                        "ref_file.str.contains('sg1') or ref_file.str.contains('sg2')"
                    ).reset_index(drop=True)
                else:
                    fq2ref_mode = fq2ref.query(
                        "not ref_file.str.contains('sg1') and not ref_file.str.contains('sg2')"
                    ).reset_index(drop=True)
                fq2ref_mode = fq2ref_mode.sample(
                    n=data_cfg["fq_num"], random_state=cfg["seed"], ignore_index=True
                )
                for fq_file, ref_file in fq2ref_mode.itertuples(index=False):
                    print(lib, data_name, mode, fq_file, ref_file)
                    ref_df = pd.read_csv(
                        data_cfg["ref_dir"] / ref_file,
                        sep="\t",
                        names=["rstart1", "ref1", "rend1", "rstart2", "ref2", "rend2"],
                    ).assign(
                        ref1=lambda df: df["ref1"].str.upper(),
                        ref2=lambda df: df["ref2"].str.upper(),
                    )
                    edit_df = (
                        pd
                        .DataFrame(
                            pd.read_csv(
                                data_cfg["fq_dir"] / f"{fq_file}.gz",
                                sep="\t",
                                header=None,
                                nrows=40 * data_cfg["sample_num"],
                            ).values.reshape(-1, 4),
                            columns=["seqname", "query", "plus", "quality"],
                        )
                        .assign(
                            query=lambda df: df["query"].str.upper(),
                        )[["query"]]
                        .drop_duplicates(ignore_index=True)
                        .head(n=data_cfg["sample_num"])
                        .assign(
                            ref_id=0,
                        )
                    )
                    (cfg["output_dir"] / lib / "predict" / mode).mkdir(
                        exist_ok=True, parents=True
                    )
                    wall_time, memory = get_bench_func(lib)(
                        ref_df=ref_df,
                        edit_df=edit_df,
                        predict_file=cfg["output_dir"]
                        / lib
                        / "predict"
                        / mode
                        / f"{fq_file}.csv",
                    )

                    fd.write(f"{data_name},{mode},{fq_file},{wall_time},{memory}\n")
                    fd.flush()
