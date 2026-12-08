import csv
import hashlib
from pathlib import Path

import openpyxl

ROOT = Path('work/final_two')
OUT = Path('outputs/final_two')
GENES = {'APOC3', 'ITIH4', 'APOH'}
EXPECTED = {
    'APOC3': {'rs964184'},
    'ITIH4': {'rs11718060', 'rs77347777'},
    'APOH': {'rs1801689', 'rs377621139'},
}
CHECKSUM = 'cd2b0a2e6c63afbc9bc838be229811cafab98857ec40f4450ea983b9c8625cad'


def write(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    source = ROOT / 'rasooly_xlsx_0.xlsx'
    assert all(hashlib.sha256(path.read_bytes()).hexdigest() == CHECKSUM
               for path in (source, ROOT / 'rasooly_xlsx_4.xlsx'))
    workbook = openpyxl.load_workbook(source, read_only=True, data_only=True)
    tools = {}
    for snp, location, gene, *_ in workbook['SD9'].iter_rows(min_row=5, values_only=True):
        if gene in EXPECTED and snp in EXPECTED[gene]:
            chrom, position = location.split(':')
            tools[snp] = (gene, int(chrom), int(position))
    assert {g: {s for s, (gene, _, _) in tools.items() if gene == g}
            for g in GENES} == EXPECTED

    candidates = {snp: set() for snp in tools}
    for snp, gene, chrom, pos, ea, oa, *_ in workbook['SD10'].iter_rows(min_row=5, values_only=True):
        if snp in tools:
            assert tools[snp] == (gene, chrom, pos)
            candidates[snp].add(tuple(sorted((ea, oa))))
    rows = []
    for snp, (gene, chrom, pos) in sorted(tools.items()):
        pairs = candidates[snp]
        assert len(pairs) == (0 if snp == 'rs377621139' else 1)
        pair = next(iter(pairs), ('', ''))
        evidence = 'Rasooly 2023 SD9 (rsID/position) and SD10 (unordered alleles)'
        if not pairs:
            evidence = 'Rasooly 2023 SD9 (rsID/position); original allele pair unavailable in SD10'
        rows.append(dict(gene=gene, assay='Fenland SomaScan v4', rsid=snp,
                         chr37=chrom, pos37=pos, a37=pair[0], b37=pair[1], evidence=evidence))
    write(ROOT / 'published_fenland_b37.csv', rows)

    published = []
    for r in workbook['SD6'].iter_rows(min_row=4, values_only=True):
        g, n, h0, h1, h2, h3, h4, model, condition, lead, pp = r[:11]
        if g in GENES:
            assert abs(sum(map(float, (h0, h1, h2, h3, h4))) - 1) < 1e-12
            conditional = model == 'Conditional'
            published.append(dict(gene=g, n_snps=n, PP_H0=h0, PP_H1=h1, PP_H2=h2,
                                  PP_H3=h3, PP_H4=h4, model=model,
                                  conditioned_snp=condition if conditional else '', top_candidate=lead,
                                  candidate_PP_given_H4=pp if conditional else '',
                                  published_SD6_marginal_column_I=condition if not conditional else '',
                                  source='Rasooly et al. 2023 SD6'))
    assert len(published) == 9
    write(OUT / 'published_fenland_sd6_coloc.csv', published)


if __name__ == '__main__':
    main()
