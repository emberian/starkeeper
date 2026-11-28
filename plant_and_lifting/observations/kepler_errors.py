"""Extract the 16 Cyg B individual-frequency uncertainties from the LEGACY catalogue.

Source: Lund et al. (2017), Table 6, DOI 10.26093/cds/vizier.18350172.
Run once to refresh the small reference table. The comparison itself is offline.
"""
import csv
from pathlib import Path
from urllib.request import urlopen

URL = ('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'
       '-source=J/ApJ/835/172/table6&KIC=12069449&-out=KIC,n,l,Freq,e_Freq,E_Freq')


def main():
    with urlopen(URL, timeout=30) as table:
        rows = [line.decode('utf-8').split() for line in table]
    data = [(int(n), int(l), float(f), float(lo), float(hi))
            for row in rows if row[:1] == ['12069449']
            for _, n, l, f, lo, hi in [row] if int(l) <= 2]
    if not all(sum(l == degree for _, l, *_ in data) >= 10 for degree in (0, 1, 2)):
        raise ValueError('Expected a solar-type oscillation spectrum for KIC 12069449')
    with Path(__file__).with_name('16cyg_b_errors.csv').open('w', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(['n', 'l', 'freq_uHz', 'lower_error_uHz', 'upper_error_uHz'])
        out.writerows(data)


if __name__ == '__main__':
    main()
