def datasets(Dataset,association,sequence):
    return [Dataset(key,source,end,'linked_unverified',True,True,[]) for key,source,end in [
      ('Njoroge_CHS','Njoroge_2026_S8','incident_all_HF'),
      ('Njoroge_AGES_RS','Njoroge_2026_S8','incident_all_HF'),
      ('Njoroge_meta','Njoroge_2026_S9','incident_all_HF'),
      ('Njoroge_ARIC_all_HF','Njoroge_2026_S15','incident_all_HF'),
      ('Njoroge_ARIC_HFpEF','Njoroge_2026_S16','incident_HFpEF'),
      ('Njoroge_ARIC_HFrEF','Njoroge_2026_S17','incident_HFrEF')]]
