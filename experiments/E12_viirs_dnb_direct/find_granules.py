"""List EOG/World Bank SVDNB granules (1-14 March 2014, night passes) whose bbox contains the candidate location."""
import json, re, urllib.request, concurrent.futures as cf
B = 'https://globalnightlight.s3.amazonaws.com/201403/'
cat = json.load(urllib.request.urlopen(B + '201403_catalog.json'))
LAT, LON = 5.36855, 94.12915
hs = [l['href'][2:] for l in cat['links'] if l['href'].startswith('./SVDNB')]
hs = [h for h in hs if int(re.search(r'd201403(\d\d)', h).group(1)) <= 14 and re.search(r'_t(\d\d)', h).group(1) in ('16','17','18','19','20','21')]
def get(h):
    j = json.load(urllib.request.urlopen(B + h)); b = j['bbox']
    return h, b
res = []
with cf.ThreadPoolExecutor(16) as ex:
    for h, b in ex.map(get, hs):
        if b[0] < LON < b[2] and b[1] < LAT < b[3]: res.append(h.replace('.json', '.tif'))
res.sort(); print('\n'.join(res)); json.dump(res, open('experiments/E12_viirs_dnb_direct/granules_covering.json', 'w'), indent=1)
