"""Recreate the modified extract from New York Fed releases (optional network step).

Python 3.10+, standard library.  Run in a fresh directory containing this file,
sources.json, NOTICE.txt, and rates.csv.  Without --retrieve, use local source
files only. The comparison never replaces the reference series.
"""
from pathlib import Path
from datetime import date, datetime, timedelta
from decimal import Decimal
from xml.etree import ElementTree as ET
from urllib.request import Request, urlopen
import argparse, csv, hashlib, io, json, time, zipfile


BASE = 'https://markets.newyorkfed.org/api/rates/secured/'
LIB = 'https://www.newyorkfed.org/medialibrary/media/markets/'
SOURCES = {
    'hist.json': BASE+'all/search.json?startDate=2020-01-01&endDate=2024-11-21',
    'long.json': BASE+'all/search.json?startDate=2024-11-22&endDate=2026-11-30',
    'indic.xlsx': LIB+'historical-indicative-sofr-data-241125',
    'early.xlsx': LIB+'request-for-public-comment-indicative-sofr-data-240718',
}
TYPES = ('TGCR', 'BGCR', 'SOFR')
for key in TYPES:
    k = key.lower()
    SOURCES[k+'.csv'] = BASE+k+'/search.csv?startDate=2020-01-01&endDate=2026-11-30'


def require(condition, description):
    if not condition:
        raise ValueError(description)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def bp(x):
    if x in ('NA', '', None):
        return ''
    y = 100*Decimal(str(x))
    require(abs(y-round(y)) < Decimal('1e-9'), ('fractional public tick', x))
    return int(round(y))


def excel(data):
    # Use raw values, never spreadsheet macros. Rows 1-6 are title and headers.
    rows = {}
    with zipfile.ZipFile(io.BytesIO(data)) as f:
        root = ET.fromstring(f.read('xl/worksheets/sheet1.xml'))
    for row in root.findall('.//{*}row'):
        if int(row.get('r')) < 7:
            continue
        rec = {c.get('r')[0]: c.findtext('{*}v') for c in row.findall('{*}c')}
        if not rec.get('A'):
            continue
        day = (date(1899, 12, 30) + timedelta(days=int(rec['A']))).isoformat()
        require(day not in rows, ('repeated indicative date', day))
        rows[day] = (int(rec['C']), bp(rec['B']))
    return rows


def rebuild(raw):
    obs = {}
    for file in ('hist.json', 'long.json'):
        for item in json.loads(raw[file], parse_float=Decimal)['refRates']:
            if item['type'] not in TYPES:
                continue
            key = item['effectiveDate'], item['type']
            require(key not in obs, ('repeated observation', key))
            require(not item.get('revisionIndicator'), ('revision', key))
            obs[key] = (int(item['volumeInBillions']), *[
                bp(item['percentRate' if p == 50 else 'percentPercentile'+str(p)])
                for p in (1, 25, 50, 75, 99)])
    alt = {}
    for code in TYPES:
        stream = csv.reader(io.StringIO(raw[code.lower()+'.csv'].decode('utf-8-sig')))
        header = next(stream)
        require(header[2] == 'Rate (%)' and header[7].startswith('Volume'), header)
        for r in stream:
            if not r:
                continue
            day = datetime.strptime(r[0], '%m/%d/%Y').date().isoformat()
            require(r[1] == code and (day, code) not in alt, ('series mismatch', day, code))
            alt[day, code] = (int(r[7]), *[bp(r[i]) for i in (3, 4, 2, 5, 6)])
    require(obs.keys() == alt.keys(), 'API keys differ')
    for k in obs:
        require(obs[k] == alt[k], ('API values differ', k, obs[k], alt[k]))
    indicative, first = excel(raw['indic.xlsx']), excel(raw['early.xlsx'])
    require(first.items() <= indicative.items(), 'indicative overlap mismatch')
    output = io.StringIO()
    writer = csv.writer(output, lineterminator='\n')
    labels = ('usd_bn', 'p01_bp', 'p25_bp', 'p50_bp', 'p75_bp', 'p99_bp')
    writer.writerow(['date']+[k.lower()+'_'+h for k in TYPES for h in labels]
                    + ['indicative_bn', 'indicative_bp'])
    dates = sorted({d for d, _ in obs})
    require(set(indicative) <= set(dates), 'missing production dates')
    for d in dates:
        writer.writerow([d]+[v for t in TYPES for v in obs[d, t]]
                        +list(indicative.get(d, ('', ''))))
    info = dict(production_dates=len(dates), matched_release_rows=len(obs),
                matched_numeric_fields=sum(x != '' for v in obs.values() for x in v),
                indicative_dates=len(indicative), early_matches=len(first),
                early_end=max(first))
    return output.getvalue().encode(), info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--retrieve', action='store_true', help='download public data to cache')
    ap.add_argument('--cache', type=Path, default=Path('raw'))
    ap.add_argument('--output', type=Path, default=Path('rebuilt.csv'))
    opts = ap.parse_args()
    raw = {}
    for k, u in SOURCES.items():
        file = opts.cache/k
        if not file.exists() and opts.retrieve:
            file.parent.mkdir(parents=True, exist_ok=True)
            req = Request(u, headers={'User-Agent': 'Economics research replication (Python)'})
            with urlopen(req, timeout=45) as response:
                data = response.read()
            file.write_bytes(data)
            time.sleep(.4)
        raw[k] = file.read_bytes()
    table, stats = rebuild(raw)
    records = {k: {'url': SOURCES[k], 'bytes': len(b), 'sha256': sha(b)}
               for k, b in raw.items()}
    print(json.dumps(stats, sort_keys=True))
    if Path('sources.json').exists():
        ref = json.loads(Path('sources.json').read_text(encoding='utf-8'))
        for k in records:
            if records[k]['sha256'] != ref['files'][k]['sha256']:
                print('Source bytes changed:', k)
        require(sha(table) == ref['rates_sha256'], 'extract changed, inspect releases')
    if Path('rates.csv').exists():
        require(table == Path('rates.csv').read_bytes().replace(b'\r\n',b'\n'), 'extract differs')
    if opts.output.resolve() == Path('rates.csv').resolve():
        raise ValueError('choose a different output file')
    opts.output.write_bytes(table)
    print('Extract SHA256', sha(table))


if __name__ == '__main__':
    main()
