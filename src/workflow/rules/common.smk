from snakemake.utils import validate
import pandas as pd
import yaml
from pathlib import Path

##### load config and sample sheets #####

validate(config, schema="../schemas/config.schema.yaml")
