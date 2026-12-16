// The browser never computes discovery ranks. Every request carries the active cohort.
import {drawTracks} from './tracks.js';
const $ = id => document.getElementById('ja-'+id);
const form=$('form'), field=name=>form.elements.namedItem(name);
const api=document.getElementById('ja').dataset.root+'api/v1/';
const esc=s=>String(s??'').replace(/[&<>"']/g,x=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[x]));
const fmt=n=>n==null?'—':n.toLocaleString('en-US');
const pct=(n,d)=>!d?'unavailable':(100*n/d).toLocaleString('en-US',{maximumFractionDigits:n/d<.001?5:2})+'%';
const pos=r=>`${fmt(r.lo)}–${fmt(r.hi)} (${esc(r.strand)})`;
const names={bulk:'SRA bulk',smartseq:'SRA Smart-seq',ccle:'CCLE within SRA',gtex:'GTEx'};
const choose=(o,v)=>Object.entries(o).map(([k,label])=>`<option value="${esc(k)}" ${k===v?'selected':''}>${esc(label)}</option>`).join('');
const message=(el,txt)=>{el.textContent=txt};
const queries=new Map();
let state,active,view,detailPage,studyDetail;
async function request(path,params,slot=path){
  queries.get(slot)?.abort();
  const controller=new AbortController();
  queries.set(slot,controller);
  const res=await fetch(`${api}${path}/?${new URLSearchParams(params)}`,{signal:controller.signal});
  if(res.redirected||!res.headers.get('content-type')?.includes('application/json'))
    throw new Error('This session may have expired. Reload the page and sign in again.');
  const json=await res.json();
  if(!res.ok)throw Object.assign(new Error(json.error||'Query failed.'),{choices:json.choices});
  return json;
}
function fail(el,e){
  if(e.name==='AbortError')return;
  el.innerHTML=`<span class="ja-error">${esc(e.message)}</span>`;
  for(const g of e.choices||[])el.insertAdjacentHTML('beforeend',
    ` <button type="button" data-eg="${esc(g.gene_id)}">${esc(g.symbol)} · ${esc(g.chrom)} · ${esc(g.gene_id)}</button>`);
}
function download(params,label){
  return label+' '+['tsv','csv'].map(format=>`<a href="${esc(api+'export/?'+new URLSearchParams({...params,format}))}">${format.toUpperCase()}</a>`).join(' · ');
}
function pager(el,total,page,size,go){
  if(total<=size){el.innerHTML='';return}
  el.innerHTML=`<div class="ja-pager"><button ${page<=1?'disabled':''}>← Previous</button> Page ${page} of ${fmt(Math.ceil(total/size))} <button ${page*size>=total?'disabled':''}>Next →</button></div>`;
  el.querySelectorAll('button').forEach((b,i)=>b.onclick=()=>go(page+(i?1:-1)));
}
function debounce(fn){
  let timer;return (...args)=>{clearTimeout(timer);timer=setTimeout(()=>fn(...args),180)};
}
field('cohort').innerHTML=choose(names,'bulk');
field('compare').innerHTML=choose({'':'None',...names},'gtex');
function filters(values={}){
  $('fields').replaceChildren();
  for(const second of [false,true]){
    const cohort=field(second?'compare':'cohort').value;
    if(!cohort)continue;
    for(const k of cohort==='gtex'?['tissue']:['study','cell_line']){
      const id=k+(second?'2':'');
      $('fields').insertAdjacentHTML('beforeend',`<label>${second?'Comparison':'Primary'} · ${k.replace('_',' ')}
        <input name="${id}" list="ja-dl${id}" placeholder="Any" maxlength="512" value="${esc(values[id])}">
        <datalist id="ja-dl${id}"></datalist></label>`);
      const update=debounce(async()=>{
        if(!field(id))return;
        const val=field(id).value.split('|'),prefix=val.pop();
        try{
          const result=await request('options',{field:k,cohort,prefix},id);
          if($('dl'+id))$('dl'+id).innerHTML=result.map(r=>`<option value="${esc([...val,r.label].join('|'))}">${fmt(r.n)} records</option>`).join('');
        }catch(e){if(e.name!=='AbortError')$('message').textContent=e.message}
      });
      field(id).onfocus=field(id).oninput=update;
    }
  }
}
field('q').oninput=debounce(async()=>{
  const q=field('q').value.trim();
  if(!q||q.includes(':'))return;
  try{
    const result=await request('suggest',{q});
    $('suggestions').innerHTML=result.map(r=>`<option value="${esc(r.label)}">${esc(r.symbol)} · ${esc(r.chrom)} · ${esc(r.gene_id)}</option>`).join('');
  }catch(e){fail($('message'),e)}
});
function url(values,replace=false){
  const params=new URLSearchParams();
  for(const [k,v] of Object.entries(values))if(v||k==='compare')params.set(k,v);
  history[replace?'replaceState':'pushState'](null,'','?'+params);
}
function submit(keep=false){
  if(!form.reportValidity())return;
  const p=Object.fromEntries(new FormData(form));p.q=p.q.trim();
  if(keep&&state?.query.q===p.q){
    p.pin=active?.key||'';
    if(state.query.transcript)p.transcript=state.query.transcript;
  }
  if(p.q.includes(':')&&p.mode==='auto'){
    $('message').textContent='Choose Exact junction, Contained in region or Overlapping region before searching.';
    field('mode').focus();return;
  }
  url(p);load(p);
}
form.onsubmit=e=>{e.preventDefault();submit(e.submitter?.closest('#ja-filters')!=null)};
for(const key of ['cohort','compare','min_runs','min_reads','rank']){
  field(key).onchange=()=>{
    if(key==='cohort'||key==='compare'){
      const v=Object.fromEntries(new FormData(form));
      for(const f of ['study','cell_line','tissue'])delete v[f+(key==='compare'?'2':'')];
      filters(v);
    }
    submit(key!=='rank');
  };
}
$('reset').onclick=()=>{filters();submit(true)};
document.getElementById('ja').addEventListener('click',e=>{
  const b=e.target.closest('[data-eg]');
  if(!b)return;
  field('q').value=b.dataset.eg;
  field('mode').value=b.dataset.eg.includes(':')?'exact':'auto';submit();
});
function restore(){
  const p=Object.fromEntries(new URLSearchParams(location.search));
  form.reset();
  for(const [k,v] of Object.entries(p)){
    const el=field(k);
    if(el&&el.tagName)el.value=v;
  }
  filters(p);
  if(Object.keys(p).some(k=>/^(study|tissue|cell_line)2?$/.test(k)&&p[k]))$('filters').open=true;
  if(!p.q){
    p.q=field('q').value='STMN2';
    p.pin='chr8:79613938-79615701:+';
  }
  load(p);
}
window.addEventListener('popstate',restore);
function navigate(changes){
  const p={...state.query,...changes};
  url(p);restore();
}
async function load(p){
  for(const ctrl of queries.values())ctrl.abort();
  $('message').textContent='Reading junctions and cohort evidence…';
  $('results').hidden=true;
  $('runs').hidden=true;
  try{
    const result=await request('search',p);
    state=result;view=null;
    $('message').textContent='';
    $('results').hidden=false;
    const l=state.location,q=state.query,m=state.models;
    const title=l.symbol||l.chrom+':'+fmt(l.lo)+'–'+fmt(l.hi);
    $('heading').textContent=title;
    $('meta').textContent=[l.gene_id,l.chrom+':'+fmt(l.lo)+'–'+fmt(l.hi)+' '+l.strand,
      state.version.reference,'Release '+state.version.release,'≥'+fmt(q.min_reads)+' reads'].filter(Boolean).join('   ·   ');
    $('tx').innerHTML=choose(Object.fromEntries(m.transcripts.map(t=>[t.transcript_id,
      (m.genes.find(g=>g.gene_id===t.gene_id)?.symbol||'')+' · '+t.transcript_id+' · '+t.exon_count+' exons'])),m.selected);
    $('tx').disabled=!m.transcripts.length;
    $('tx').onchange=()=>navigate({transcript:$('tx').value,pin:active?.key||''});
    $('download').innerHTML=download(q,'All matching rows');
    const c=state.counts;
    $('count').textContent=`${fmt(state.total)} matching · ${fmt(c.prevalent)} meet support · ${fmt(c.outside)} outside reference · ${fmt(c.recurring)} recurring`;
    $('limit').textContent=`${state.shown.length} arcs selected from ${fmt(state.unfiltered)} source pairs. Width scales with log detection %. Crosses mark no qualifying runs. `+
      state.cohorts.map(g=>`${names[g.cohort]} · ${fmt(g.eligible)} eligible · ${fmt(g.excluded)} excluded`).join(' / ');
    $('recs').hidden=!state.recommendations.length||q.mode==='exact';
    if(!$('recs').hidden){
      $('recs').innerHTML='<h2>Studies for the initial ranked selection</h2><p>Ordered by junctions with at least two supporting sample IDs, then distinct supporting sample IDs. Click an intron to inspect its evidence.</p>'+
      state.recommendations.map(r=>`<div class="ja-card">${studyLink(r)} · ${esc(r.title)}<p>${r.multiple} pairs with ≥2 sample IDs · ${fmt(r.runs)} of ${fmt(r.eligible)} runs across the selection</p>${state.shown.filter(d=>r.ids.includes(d.tracks[0].id)).map(d=>`<button data-k="${esc(d.key)}">${pos(d)}</button>`).join('')}</div>`).join('');
    }
    $('runs').hidden=true;
    table();
    pager($('pages'),state.total,q.page,q.size,page=>navigate({page,pin:state.rows.length?active?.key||'':''}));
    const pin=state.shown.find(d=>d.key===q.pin);
    select(pin||state.rows[0]||state.shown[0],false);
  }catch(e){fail($('message'),e)}
}
function table(){
  $('rows').innerHTML=`<table><thead><tr><th>Intron</th><th>Reference</th>${state.cohorts.map(g=>'<th>'+names[g.cohort]+'</th>').join('')}<th>Reads</th></tr></thead><tbody>${state.rows.map(d=>`<tr data-k="${esc(d.key)}"><td><button class="ja-link">${pos(d)}</button></td><td class="${d.reference==='pair'?'':'ja-alt'}">${d.reference}</td>${d.tracks.map((r,i)=>`<td title="${pct(r.runs,state.cohorts[i].eligible)}">${state.cohorts[i].eligible?fmt(r.runs):'—'}</td>`).join('')}<td>${fmt(d.tracks[0].reads)}</td></tr>`).join('')}</tbody></table><p>Cohort columns count qualifying runs. Reads are summed over qualifying primary runs.</p>`;
}
for(const key of ['rows','recs'])$(key).onclick=e=>{
  const k=e.target.closest('[data-k]')?.dataset.k;
  if(k){
    select([...state.rows,...state.shown].find(d=>d.key===k));
    if(innerWidth<=1100||key==='recs')$('evidence').scrollIntoView({block:'start'});
  }
};
const browser = $('browser');
let drawnWidth = 0;
function draw(){
  drawnWidth = browser.clientWidth;
  try{view=drawTracks(browser,state,active,view,names,select,$('caption'))}
  catch(e){browser.textContent='Could not draw the tracks. Select junctions from the table.'}
}
new ResizeObserver(() => {
  if (state && !$('results').hidden && browser.clientWidth !== drawnWidth) {
    draw();
  }
}).observe(browser);
$('zoom').onclick=e=>{
  if(!view||e.target.tagName!=='BUTTON')return;
  const {pan,zoom}=e.target.dataset, span=view.hi-view.lo,mid=(view.lo+view.hi)/2;
  if(pan){view.lo+=span*.3*pan;view.hi+=span*.3*pan}
  else if(+zoom===0)view=null;
  else if(span*zoom>15&&span*zoom<1e7)view={lo:mid-span*zoom/2,hi:mid+span*zoom/2};
  draw();
};
function exact(){
  return {...state.query,q:active.key,mode:'exact',strand:'',page:1,size:10,pin:'',transcript:''};
}
function select(row,remember=true){
  active=row;
  if(remember)url({...state.query,pin:row?.key||''},true);
  $('rows').querySelectorAll('[data-k]').forEach(tr=>tr.classList.toggle('ja-active',tr.dataset.k===row?.key));
  $('runs').hidden=true;queries.get('runs')?.abort();queries.get('detail')?.abort();
  draw();
  if(!row){
    $('evidence').textContent=!state.cohorts[0].eligible?'No eligible primary records. Check the selected study, tissue or sequencing strategy.':state.rows.length?'Select a junction to inspect its evidence.':'No junction meets these filters. Try lowering the minimum or showing all source junctions.';
    $('caption').textContent='No selection';return;
  }
  $('caption').textContent='Selected · '+row.key+' · '+fmt(row.tracks[0].runs)+' qualifying primary runs';
  detailPage=[1,1];loadEvidence();
}
function studyLink(r){
  return `<a href="https://www.ncbi.nlm.nih.gov/sra/?term=${encodeURIComponent(r.label)}" target="_blank" rel="noopener noreferrer">${esc(r.label)} ↗</a>`;
}

async function loadEvidence(){
  const panel=$('evidence');
  panel.innerHTML='<h2>Junction evidence</h2><p>Loading observed support…</p>';
  try{
    const d=await request('detail',{...exact(),page:detailPage[0],compare_page:detailPage[1]});
    studyDetail=d;
    const row=d.junction;

    const ref=row.reference==='pair'?'Reference pair':row.reference==='unknown'?'Unresolved strand':'Outside reference';
    const bool=x=>x==null?'unknown':x?'known':'unmatched';
    panel.innerHTML=`<div class="ja-tag">${ref} · ≥${state.query.min_reads} reads per run</div>
      <h2>${esc(row.chrom)}:${pos(row)}</h2>
      <p>Donor ${bool(row.donor_known)} · Acceptor ${bool(row.acceptor_known)}${row.genes.length?' · '+esc(row.genes.join(', ')):''}</p>`+
      row.tracks.map((r,i)=>{
        const g=d.cohorts[i],gt=g.cohort==='gtex',list=d.groups[i];
        const button=`<button data-inspect="${i}">View supporting runs</button>`;
        const body=gt?list.map((x,j)=>`<button class="ja-tissue" data-inspect="${i}" data-group="${j}">
          <span>${esc(x.label||'Unknown tissue')}</span><span><i style="width:${x.runs*100/x.eligible}%"></i></span><span>${fmt(x.runs)} / ${fmt(x.eligible)} · ${pct(x.runs,x.eligible)}</span></button>`).join(''):
          list.map((x,j)=>`<div class="ja-card">${studyLink(x)} · ${fmt(x.runs)} / ${fmt(x.eligible)} runs · ${pct(x.runs,x.eligible)}
          <p>${esc(x.title||'Study title unavailable')}</p><button data-inspect="${i}" data-group="${j}">Inspect runs</button>
          ${fmt(x.samples)} sample IDs · median ${fmt(x.med)} reads</div>`).join('');
        return `<h3>${names[g.cohort]} · ≥${state.query.min_reads} reads</h3>
          <div class="ja-total">${g.eligible?fmt(r.runs)+' / '+fmt(g.eligible)+(gt?' records':' runs'):'No eligible records'}<small>${pct(r.runs,g.eligible)}</small></div>
          <p>${fmt(r.reads)} qualifying reads · Median ${fmt(r.median)} · ${fmt(g.excluded)} excluded</p>
          <div class="ja-stats"><span><b>${fmt(r.samples)}</b>Sample IDs</span>${gt?`<span><b>${fmt(r.donors)}</b>Donors with IDs</span>`:
            `<span><b>${fmt(r.studies)}</b>Study IDs</span><span><b>${fmt(r.repeated)}</b>Studies with ≥2 sample IDs</span>`}</div>
          <p>${r.id==null?'No matching source row':`Snaptron ID ${r.id} · ${r.snaptron_annotated?'Annotated':'Unannotated'} · ${esc(r.left_motif)} / ${esc(r.right_motif)}`}</p>
          ${r.runs?button:''}
          ${body?`<details ${i&&detailPage[i]===1?'':'open'}><summary>${gt?'Tissue distribution':'Studies ranked by supporting sample IDs'} (${fmt(list[0].total)})</summary>${body}<div id="ja-group${i}"></div></details>`:''}`;
      }).join('');
    d.groups.forEach((list,i)=>{
      if(list.length&&d.cohorts[i].cohort!=='gtex')
        pager($('group'+i),list[0].total,detailPage[i],10,n=>{detailPage[i]=n;loadEvidence()});
    });
    panel.onclick=e=>{
      const b=e.target.closest('[data-inspect]');if(!b)return;
      const i=+b.dataset.inspect;
      const g=b.dataset.group==null?undefined:studyDetail.groups[i][+b.dataset.group].label||'';
      showRuns(i,g,1);
    };
  }catch(e){fail(panel,e)}
}
async function showRuns(i,group,page){
  const el=$('runs');
  el.hidden=false;
  el.innerHTML='<p>Retrieving contributing runs…</p>';
  el.scrollIntoView({block:'start'});
  const p={...exact(),page,size:25,track:i};
  if(group!==undefined)p.group=group;
  try{
    const d=await request('runs',p);
    el.innerHTML=`<div class="ja-bar"><h2>${esc(active.key)} · ${names[d.cohorts[i].cohort]} · ${esc(group??'All groups')}</h2><div>${download({...p,kind:'runs'},'All supporting runs')}</div></div>
    <p>${fmt(d.rows[0]?.total||0)} runs meet ≥${p.min_reads} reads. IDs and counts come from ${d.cohorts[i].dataset}.</p>
    <div class="ja-scroll"><table><thead><tr><th>Run</th><th>Sample ID</th><th>Donor</th><th>Study</th><th>Tissue / cell line</th><th>Rail ID</th><th>Reads</th></tr></thead>
    <tbody>${d.rows.map(x=>`<tr>${[x.run,x.sample_id,x.donor,x.study,x.tissue||x.cell_line,x.rail_id,fmt(x.reads)].map(v=>`<td>${esc(v??'—')}</td>`).join('')}</tr>`).join('')}</tbody></table></div><div id="ja-more"></div>`;
    pager($('more'),d.rows[0]?.total||0,page,p.size,n=>showRuns(i,group,n));
  }catch(e){fail(el,e)}
}
restore();
