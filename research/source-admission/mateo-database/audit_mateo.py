"""Read-only physical-index inventory of Mateo Romero et al. (2025).
Usage: python audit_mateo.py '/path/PV database.zip' [output.json]
No MySQL execution, row decoding, credentials, paths stored in records, or data export.
"""
import hashlib, json, re, sys, zipfile, zlib
from pathlib import Path

SHA='e6bbe5a617548be021d110d599a76f83a721a9c3de13c21949915882c4b0b75b'
N=16384

def be(b,i,n):
    return int.from_bytes(b[i:i+n], 'big')

def audit(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    tables=[]; page_count=0; chain_records=0; delete_marked=0
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        members=[i for i in z.infolist() if not i.is_dir()]
        payloads=[i.filename for i in members if re.search(r'\.(tif|tiff|png|jpe?g|nef|bmp|mat|npy|npz|xlsx?|csv|txt|dat)$',i.filename,re.I) and not i.filename.startswith('docker/mysql_data/mysql/')]
        assert not payloads
        for item in sorted(members,key=lambda x:x.filename):
            if not item.filename.startswith('docker/mysql_data/appdb/') or not item.filename.endswith('.ibd'):continue
            b=z.read(item); assert len(b)%N==0
            pages={}; candidates=[]
            for offset in range(0,len(b),N):
                p=b[offset:offset+N];typ=be(p,24,2)
                if typ==17853:
                    for m in re.finditer(rb'\x78[\x01\x5e\x9c\xda]',p):
                        try:j=json.loads(zlib.decompress(p[m.start():]))
                        except (ValueError,zlib.error,UnicodeError):continue
                        d=j.get('dd_object',{}) if isinstance(j,dict) else {}
                        if d.get('columns') and d.get('indexes'):candidates.append((j.get('mysqld_version_id'),d))
                if typ!=17855:continue
                no=offset//N;assert be(p,4,4)==no and be(p,64,2)==0
                assert be(p,42,2)&0x8000 and p[99:107]==b'infimum\0' and p[112:120]==b'supremum'
                # Independently traverse the compact record linked list.
                pos=99;seen=set();marked=0
                while True:
                    pos=(pos+be(p,pos-2,2))%N
                    if pos==112:break
                    assert 120<=pos<N-8 and pos not in seen
                    seen.add(pos);marked+=bool(p[pos-5]&0x20)
                assert len(seen)==be(p,54,2)
                pages[no]=(be(p,66,8),len(seen),marked)
                page_count+=1;chain_records+=len(seen);delete_marked+=marked
            assert candidates
            roots=set()
            for version,d in candidates:
                primary=[x for x in d['indexes'] if x.get('name')=='PRIMARY' or x.get('name')=='GEN_CLUST_INDEX']
                assert len(primary)==1
                v=dict(part.split('=',1) for part in primary[0]['se_private_data'].strip(';').split(';'))
                roots.add((int(v['id']),int(v['root'])))
            assert len(roots)==1
            index,root=roots.pop();assert pages[root][0]==index
            assert sum(p[0]==index for p in pages.values())==1
            # SDI may contain stale versions. Choose last decoded schema for display only;
            # the primary index identity is independently checked across every candidate.
            version,d=candidates[-1]
            visible=[c['name'] for c in d['columns'] if c.get('hidden')==1]
            tables.append(dict(table=d['name'],schema_candidates=len(candidates),schema_version=version,primary_index=index,primary_leaf_page=root,physical_primary_records=pages[root][1],primary_delete_marked=pages[root][2],visible_column_names=visible,index_leaf_pages=len(pages)))
    assert len(tables)==26 and page_count==74 and chain_records==285 and delete_marked==0
    return dict(status='PASS_STRUCTURAL_ONLY',doi='10.5281/zenodo.15719875',archive_sha256=SHA,archive_crc='PASS',application_tables=len(tables),index_leaf_pages_checked=page_count,physical_record_chain_entries=chain_records,delete_marked_chain_entries=delete_marked,standalone_measurement_payload_candidates=len(payloads),tables=tables,admission='HOLD: database architecture and physical records only; no verified relational data, external IV curves, EL images, same-unit references, or joint uncertainty. Not a SQL row count or empirical cohort.')

if __name__=='__main__':
    result=audit(Path(sys.argv[1]));s=json.dumps(result,indent=2,ensure_ascii=False)+'\n'
    if len(sys.argv)>2:Path(sys.argv[2]).write_text(s,encoding='utf-8')
    else:print(s,end='')
