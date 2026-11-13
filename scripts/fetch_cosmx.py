"""Fetch selected original CosMx archive members via validated HTTP byte ranges."""
import urllib.request, io, zipfile, pathlib, json, hashlib, sys, zlib
class Remote(io.RawIOBase):
 def __init__(self,url):
  self.url=url; self.pos=0
  self.size=int(urllib.request.urlopen(urllib.request.Request(url,method="HEAD"),timeout=120).headers["Content-Length"])
 def seekable(self): return True
 def seek(self,n,w=0):
  self.pos=n if w==0 else self.pos+n if w==1 else self.size+n
  return self.pos
 def tell(self): return self.pos
 def read(self,n=-1):
  n=self.size-self.pos if n<0 else min(n,self.size-self.pos)
  if n<=0:return b""
  chunks=[]
  while n:
   k=min(n,8*1024*1024)
   req=urllib.request.Request(self.url,headers={"Range":f"bytes={self.pos}-{self.pos+k-1}"})
   with urllib.request.urlopen(req,timeout=180) as r:
    if r.status!=206 or not r.headers.get("Content-Range", "").startswith(f"bytes {self.pos}-"):raise ValueError("Server did not honor byte range")
    b=r.read()
   if len(b)!=k:raise ValueError("Incomplete response")
   chunks.append(b); self.pos+=k; n-=k
  return b"".join(chunks)
for name in ["NormalLiverFiles","LiverCancerFiles"]:
 url="https://smi-public.objects.liquidweb.services/"+name+".zip"
 z=zipfile.ZipFile(Remote(url))
 root=pathlib.Path("data/public_source")/name;root.mkdir(parents=True,exist_ok=True)
 (root/"archive_index.json").write_text(json.dumps([dict(name=i.filename,size=i.file_size,compressed=i.compress_size,crc=i.CRC) for i in z.infolist()],indent=2))
 if "--list" in sys.argv:
  for i in z.infolist():
   if ("F001" in i.filename or "FOV001" in i.filename or i.file_size<100000) and not i.is_dir(): print(i.filename,i.file_size,flush=True)
  continue
 selected=[i for i in z.infolist() if not i.is_dir() and (("FOV001/" in i.filename and any(t in i.filename for t in ["complete_code_cell_target_call_coord", "total_unambiguous_complete_calls"])) or ("F001" in i.filename and any(s in i.filename for s in ["/CellComposite/", "/FOV001/", "/Morphology2D/", "/Morpohology2D/"]) and "/Morphology3D/" not in i.filename))]
 records=[]
 for i in selected:
  dest=root/pathlib.Path(i.filename).name
  if "/Morphology2D/" in i.filename or "/Morpohology2D/" in i.filename: dest=root/("raw_"+dest.name)
  valid = dest.exists() and dest.stat().st_size==i.file_size
  if valid:
   crc=0
   with dest.open("rb") as cached:
    while True:
     block=cached.read(4*1024*1024)
     if not block:break
     crc=zlib.crc32(block,crc)
   valid=(crc & 0xffffffff)==i.CRC
  if not valid:
   print("Downloading",i.filename,i.file_size,flush=True)
   temp=dest.with_suffix(dest.suffix+".part")
   with z.open(i) as source,temp.open("wb") as out:
    while True:
     b=source.read(4*1024*1024)
     if not b:break
     out.write(b)
   temp.replace(dest)
  records.append(dict(url=url,member=i.filename,bytes=i.file_size,crc32=f"{i.CRC:08x}",sha256=hashlib.sha256(dest.read_bytes()).hexdigest()))
 (root/"download_manifest.json").write_text(json.dumps(records,indent=2))
 print(name,len(records),"files ready",flush=True)
