![Logo](.assets/biotiles-template.png)

## biotiles/tiberius

This tile performs genome annotation with tiberius and subsequent functional annotation of the predicted gene models with interproscan.


### Requirements

- Interproscan V5.77-108 (this exact version, because it is bound to the used container). The full package needs to be extracted inside the `data/external` directory.
- Locally installed Singularity/Apptainer
- Locally installed Snakemake v6.0.2 
- Optional: A SLURM cluster

```
snakemake all --use-singularity --singularity-args "-B /tmp:/usertmp" --jobs 1001 --cluster-config data/cluster_config-slurm.yaml --cluster "$(pwd)/bin/immediate-submit/immediate_submit.py {dependencies} slurm" --immediate-submit -pr --notemp --latency-wait 600 --dry
```



