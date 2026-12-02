"""
Helpers for getting the most specific configurations in a YAML config,
that is sample > tissue > default. More specific settings override less
specific ones in the dictionary.
""" 
import collections.abc
from typing import Dict, List

def _list_to_dict(li: List) -> Dict:
    """Transform the list of tissue elements in YAML to a dict with name:parameters key-value pairs"""
    return {el['name']: el['parameters'] for el in li}

def _update(d1: Dict, d2: Dict) -> Dict:
    """Update keys from one dictionary with the values from another (recursively)"""
    for k, v in d2.items():
        if isinstance(v, collections.abc.Mapping):
            d1[k] = _update(d1.get(k, {}), v)
        else:
            d1[k] = v
    return d1

def get_parameters(config: Dict, tissue: str, sample: str = None) -> Dict:
    """Get the most specific configuration values (default < tissue < sample)"""
    config_tissue = _update(config['default'], _list_to_dict(config['tissue']).get(tissue, {}))
    if sample:
        return _update(config_tissue , _list_to_dict(config['sample']).get(sample, {}))
    return config_tissue
