"""Build the static, searchable blog index. Python standard library only.
Run from the repository root; --check verifies freshness without writing.
"""
from pathlib import Path
from collections import Counter
import argparse,html,json,re,sys
HERE=Path(__file__).resolve().parent
CATEGORIES=[
 ('sequencing','Sequencing & Multiomics','测序与多组学','From molecular signals to biological questions.','01'),
 ('machine-learning','Machine Learning & DL','机器学习与深度学习','Train, interpret and evaluate biological models.','02'),
 ('statistics','Statistics & Study Design','统计思维与研究设计','Ask what the evidence can actually support.','03'),
 ('workflows','Workflows & Reproducibility','工作流与可重复分析','Build analyses that others can inspect and rerun.','04'),
 ('notes','Research Notes','科研与个人随笔','The people and learning behind the work.','05')]
ROUTES=[
 ('01','From signal to biology','从测序信号到生物学解释','Measure → quantify → interpret',[
 '2026-10-11atacseq','2026-11-12atac-detection-depth','2026-11-13atac-footprint-bias','2026-11-07peak-gene-links','2026-11-23caqtl-colocalization']),
 ('02','From training to trust','从训练成功到评估可信','Split → learn → calibrate → evaluate',[
 '2026-10-12machine-learning-mistakes','2026-11-24protein-similarity-split','2026-11-30weighted-bce-probabilities','2026-11-29temperature-scaling','2026-12-09conformal-subgroup-coverage']),
 ('03','From script to workflow','从脚本到可重复项目','Organize → configure → run → verify',[
 '2026-09-25nextflow-pipelines','2026-09-28nf-core-customize','2026-09-30nextflow-aws','2026-10-07scrnaseq'])]
ICONS={
 'sequencing':'<path d="M6 3c12 6 0 12 12 18M18 3C6 9 18 15 6 21M8 5h8M8 19h8M8 10h8M8 14h8"/>',
 'machine-learning':'<circle cx="5" cy="6" r="2"/><circle cx="5" cy="18" r="2"/><circle cx="12" cy="12" r="2"/><circle cx="19" cy="5" r="2"/><circle cx="19" cy="19" r="2"/><path d="m7 7 3.5 3.5M7 17l3.5-3.5M13.5 10.5 17.5 6.5M13.5 13.5l4 4"/>',
 'statistics':'<path d="M4 3v17h17M8 16v-5M13 16V7M18 16V4"/>',
 'workflows':'<rect x="3" y="3" width="6" height="6" rx="1"/><rect x="15" y="15" width="6" height="6" rx="1"/><path d="M9 6h9v9M6 9v9h9"/>',
 'notes':'<path d="M5 3h10l4 4v14H5zM14 3v5h5M8 12h8M8 16h6"/>'}
def esc(s):return html.escape(str(s),quote=True)
def icon(key):return '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.5" aria-hidden="true">'+ICONS[key]+'</svg>'
def scalar(text,key):
 if not text.startswith('---\n'):return ''
 front=text.split('---',2)[1]
 match=re.search(r'^'+re.escape(key)+r':\s*(.+)$',front,re.M)
 if not match:return ''
 v=match[1].strip()
 if v.startswith('"'):
  try:return json.loads(v)
  except json.JSONDecodeError:pass
 return v.strip("'\"")
def title(text):
 return scalar(text,'title') or next((line.lstrip('# ').strip() for line in text.splitlines() if line.startswith('# ')),'Untitled')
def plain(s):
 s=re.sub(r'!\[[^\]]*\]\([^)]*\)','',s)
 s=re.sub(r'\[([^\]]*)\]\([^)]*\)',r'\1',s)
 return re.sub(r'\s+',' ',re.sub(r'[*`_]','',s)).strip()
def excerpt(text):
 desc=scalar(text,'description')
 if desc:
  s=plain(desc)
 else:
  body=text.split('---',2)[2] if text.startswith('---\n') else text
  s=''
  for para in body.split('\n\n'):
   candidate=para.strip()
   if not candidate or candidate.startswith(('#','!',':::','```','*Backfilled','*Rewritten','*本文于','*2026 年','*本篇','<','|')):continue
   candidate=plain(candidate)
   if len(candidate)>35:s=candidate;break
 words=s.split()
 return ' '.join(words[:28]).rstrip(',;:')+'…' if len(words)>28 else s
def tags_for(name,text):
 source=scalar(text,'categories')
 tags=[]
 # Curated searchable vocabulary, independent of primary categories.
 probes=[('Single-cell',r'single.cell|scrna|scatac|cell types?|cells|methylvi|单细胞'),('Epigenomics',r'atac|chromatin|cut.?tag|methyl|motif|caqtl|染色质|甲基化'),('RNA-seq',r'rna.seq|transcript|scrna|rna.velocity'),('Protein',r'protein|peptide|residue|蛋白'),('Nextflow',r'nextflow|nf.core'),('Python',r'```python|python'),('R',r'```r\b|base.r|plots by r'),('Uncertainty',r'conformal|uncertainty|calibrat|temperature.scal|概率|不确定')]
 searchable=(name+' '+text).lower()
 for label,pattern in probes:
  if re.search(pattern,searchable,re.I):tags.append(label)
 return tags

def build(blog):
 mapping=json.loads((HERE/'classification.json').read_text());assigned={}
 covers=json.loads((HERE/'covers.json').read_text())
 for category,dirs in mapping.items():
  if category not in {x[0] for x in CATEGORIES}:raise ValueError('Unknown category: '+category)
  for name in dirs:
   if name in assigned:raise ValueError('Duplicate category assignment: '+name)
   assigned[name]=category
 posts=[]
 for d in sorted(blog.iterdir()):
  if not d.is_dir() or not re.match(r'^\d{4}-\d{2}-\d{2}',d.name):continue
  src=next((d/f for f in ['index.qmd','index.md'] if (d/f).exists()),None)
  if src is None:continue # incomplete materials are not articles
  text=src.read_text();category=scalar(text,'primary-category') or assigned.get(d.name)
  if category not in {x[0] for x in CATEGORIES}:raise ValueError('Assign a primary-category or add to classification.json: '+d.name)
  if scalar(text,'draft').lower()=='true':continue
  zh=d/'index-chinese.md';ztext=zh.read_text() if zh.exists() else ''
  image=covers.get(d.name,{}).get('image') or scalar(text,'image')
  if not image:
   match=re.search(r'!\[[^\]]*\]\(([^)]+)\)',text)
   image=match[1] if match else ''
  if image and not image.startswith('http'):
   if not (d/image).is_file():raise ValueError('Missing thumbnail: '+str(d/image))
   image='blog/'+d.name+'/'+image
  body=text.split('---',2)[-1] if text.startswith('---\n') else text
  posts.append(dict(id=d.name,date=d.name[:10],title=title(text),title_zh=title(ztext) if ztext else '',category=category,
    tags=tags_for(d.name,text+' '+ztext),description=excerpt(text),image=image,cover_fit=covers.get(d.name,{}).get('fit','contain'),
    href='blog/'+d.name+'/index.html',zh_href='blog/'+d.name+'/index-chinese.html' if ztext else '',reading_minutes=max(1,round(len(re.findall(r'\b\w+\b',body))/220))))
 posts.sort(key=lambda x:(x['date'],x['id']),reverse=True)
 known={p['id']:p for p in posts};counts=Counter(p['category'] for p in posts)
 labels={x[0]:x[1] for x in CATEGORIES}
 out=['<div class="blog-catalog" id="blog-library" data-topics="'+esc(json.dumps(labels))+'">',
 '<section class="bc-archive" aria-labelledby="bc-results-title"><header class="bc-feed-heading"><h1 id="bc-results-title">Blog Feed</h1><span class="bc-heading-rule" aria-hidden="true"></span><button type="button" data-topic="all" aria-pressed="true">All Blog Posts</button></header>',
 '<div class="bc-toolbar"><p class="bc-status" id="bc-status" role="status" aria-live="polite">'+str(len(posts))+' posts</p><div class="bc-controls"><label class="bc-search"><span class="bc-sr-only">Search in English or Chinese</span><input type="search" id="bc-search" placeholder="Search posts… / 搜索" autocomplete="off"></label><label><span class="bc-sr-only">Sort posts</span><select id="bc-sort"><option value="newest">Newest first</option><option value="oldest">Oldest first</option></select></label></div></div><div class="bc-article-grid" id="bc-articles">']
 for p in posts:
  search=' '.join([p['title'],p['title_zh'],p['description'],p['category'],labels[p['category']],next(x[2] for x in CATEGORIES if x[0]==p['category']),*p['tags']])
  out.append(f'<article class="bc-article" data-category="{p["category"]}" data-date="{p["date"]}" data-search="{esc(search.lower())}" data-id="{p["id"]}">')
  out.append(f'<a class="bc-article-image" href="{esc(p["href"])}" aria-label="{esc(p["title"])}">'+(f'<img src="{esc(p["image"])}" alt="" style="object-fit:{p["cover_fit"]}" loading="lazy" decoding="async">' if p['image'] else '<span class="bc-placeholder">BIOINFORMATICS<br>Notes & methods</span>')+'</a>')
  out.append(f'<h2><a href="{esc(p["href"])}">{esc(p["title"])}</a></h2><p class="bc-description">{esc(p["description"])}</p><div class="bc-post-meta"><time datetime="{p["date"]}">{p["date"]}</time>')
  if p['zh_href']:out.append(f'<a href="{esc(p["zh_href"])}" lang="zh" aria-label="阅读：{esc(p["title_zh"])}">中文</a>')
  out.append('</div></article>')
 out+=['</div><div class="bc-empty" id="bc-empty" hidden><h2>No posts found.</h2><p>Try another keyword or category.</p><button type="button" id="bc-reset">Clear filters</button></div><div class="bc-more"><button type="button" id="bc-more" hidden>More posts ↓</button></div></section>',
 '<details class="bc-reading" id="reading-paths"><summary>Reading guides <span lang="zh">阅读路线</span></summary><div class="bc-guides">']
 for number,label,zh,subtitle,ids in ROUTES:
  out.append(f'<section><h2>{label}</h2><p lang="zh">{zh}</p><ol>')
  for name in ids:
   p=known[name];out.append(f'<li><a href="{esc(p["href"])}">{esc(p["title"])}</a></li>')
  out.append('</ol></section>')
 out+=['</div></details></div>']
 return '\n'.join(out)+'\n',json.dumps({'categories':[dict(id=k,title=t,title_zh=z,count=counts[k]) for k,t,z,_,_ in CATEGORIES],'articles':posts},ensure_ascii=False,indent=2)+'\n'
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('--blog-root',type=Path,default=HERE.parent);parser.add_argument('--check',action='store_true');args=parser.parse_args()
 markup,data=build(args.blog_root.resolve())
 for name,content in [('home.html',markup),('catalog.json',data)]:
  p=HERE/name
  if args.check:
   if not p.exists() or p.read_text()!=content:sys.exit('Stale catalog. Run python3 blog/_catalog/build_catalog.py')
  else:p.write_text(content)
 print(('Verified' if args.check else 'Indexed')+' '+str(len(json.loads(data)['articles']))+' unique articles in five collections.')
