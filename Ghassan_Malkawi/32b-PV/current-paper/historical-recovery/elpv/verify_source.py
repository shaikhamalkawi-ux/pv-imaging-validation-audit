import hashlib, pathlib, zipfile, csv,json,sys
from collections import Counter
root=pathlib.Path(sys.argv[1]); out=pathlib.Path(sys.argv[2]); out.mkdir(parents=True,exist_ok=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
parts={}; keys=Counter(); manifest=list(csv.DictReader((root/'SOURCE_MANIFEST_SHA256.csv').open()))
for line in (root/'PARTS_SHA256SUMS.txt').read_text().splitlines():
    h,n=line.split(); p=root/n; assert sha(p.read_bytes())==h and p.stat().st_size<104857600
    z=zipfile.ZipFile(p); assert z.testzip() is None; parts[n]=z
    for x in z.infolist():
        if not x.is_dir():keys[(n,x.filename)]+=1
seen=Counter(); files=[]
for row in manifest:
    assert row['type']=='file'; rel=pathlib.PurePosixPath(row['relative_path']); assert not rel.is_absolute() and '..' not in rel.parts
    m=json.loads(row['parts_mapping']); b=b''.join(parts[x['zip']].read(x['entry']) for x in sorted(m,key=lambda x:x['offset']))
    for x in m:
        bb=parts[x['zip']].read(x['entry']); assert len(bb)==int(x['size']) and sha(bb)==x['sha256'];seen[(x['zip'],x['entry'])]+=1
    assert len(b)==int(row['size_bytes']) and sha(b)==row['sha256']; dest=out.joinpath(*rel.parts);dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(b);files.append(str(rel))
assert seen==keys and len(files)==len(set(files))==722
# Independent official Dataverse inventory bundled with original archive (not re-downloaded from Dataverse in this run).
old=list(csv.DictReader((out/'SOURCE_FILE_CHECKSUMS.csv').open())); assert len(old)==721
for r in old:
    p=out/r['source_filename']; p=p if p.is_file() else out/'data'/r['source_filename'];b=p.read_bytes();assert len(b)==int(r['source_bytes']) and sha(b)==r['source_sha256']==r['local_sha256']
assert sha((out/'data.csv').read_bytes())=='69d0ad11f6a0667d85dfef622a1f3ac67a7d6da908131d09c505ca5fcaccfa90'
print(json.dumps({'part_hashes_pass':len(parts),'source_files_pass':len(files),'prior_dataverse_inventory_pass':len(old),'unique_source_paths':len(set(files)),'png_count':len(list((out/'data').glob('*.png'))),'crc':'PASS','exact_coverage':'PASS'},indent=2))
