# Mateo Romero database: physical source inventory

Source: Mateo Romero et al. (2025), [Dataset for the Electrical and Imaging-Based Characterization of Photovoltaic Cells and Modules](https://doi.org/10.5281/zenodo.15719875). Zenodo describes a MySQL database architecture and classifies the deposited resource as software.

Reproduce from the original provider archive:
```bash
python audit_mateo.py '/path/PV database.zip' QA.json
```

Required original archive SHA-256: `e6bbe5a617548be021d110d599a76f83a721a9c3de13c21949915882c4b0b75b`. Standard-library Python; no database server, raw record values, credentials or external files are needed or published.

## Executed checks
- ZIP CRC passed; 223 non-directory members. All except the Docker Compose configuration reside under the supplied MySQL data directory.
- 26 application tables inspected through embedded serialized dictionary information (SDI). The primary or generated clustered-index identity agreed across recovered SDI candidates in each table.
- 74 ordinary index leaf pages checked; direct traversal of compact-record chains agreed with stored user-record counts on every page. 285 physical chain entries across these pages, none delete-marked. Secondary indexes repeat records; this total is not a row count.
- Primary-index physical record counts: IV Curve 2, PV Module 2, EL 9, EL_outdoors 8, PV Cell 7, Sampling 8. These are on-disk record counts, not verified SQL-visible rows or independent samples.
- No standalone image or electrical trace files in the inspected archive. The IV and EL table schemas reference external file paths; schema presence does not establish measurement data availability.
- A second execution reproduced the QA JSON byte-for-byte.

Page structure references: [MySQL page header definitions](https://dev.mysql.com/doc/dev/mysql-server/latest/page0types_8h.html), [file page types](https://dev.mysql.com/doc/dev/mysql-server/latest/fil0fil_8h_source.html), and [record layout](https://dev.mysql.com/doc/dev/mysql-server/latest/rem0rec_8h.html). These checks concern the exact locked archive; no general InnoDB recovery capability is claimed.

**Disposition:** preserve as database-architecture evidence only; HOLD for the electrical/EL validation task. No SQL engine recovery, logical joins, physical identity authentication, reference/current matching, or uncertainty assessment was performed. No new experimental cohort or performance result is admitted. No private/raw database content is redistributed. R255 remains the latest completed scientific development, and the adopted R244 manuscript remains unchanged.
