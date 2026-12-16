// Full precision genomic coordinates stay in the model; only drawing uses floats.
const fmt=x=>x.toLocaleString('en-US');
export function drawTracks(el,data,selected,view,names,choose,caption){
  const NS='http://www.w3.org/2000/svg';
  function node(tag,attrs,parent,txt){
    const n=document.createElementNS(NS,tag);
    for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);
    if(txt!=null)n.textContent=txt;
    if(parent)parent.append(n);
    return n;
  }
  const l=data.location,sets=data.cohorts,H=88+sets.length*105;
  // Match the scrollable SVG's minimum width so mobile labels stay legible.
  const svgWidth = Math.max(810, el.clientWidth);
  const start = 150;
  const width = svgWidth - start - 28;
  const svg=node('svg',{class:'ja-tracks',viewBox:`0 0 ${svgWidth} ${H}`,'aria-label':'Exons and observed junctions'});
  const label=(x,y,s)=>node('text',{x,y},svg,s);
  const path=(d,stroke,parent=svg,other={})=>node('path',{d,fill:'none',stroke,...other},parent);
  const list=data.shown.filter(r=>r.key!==selected?.key);
  if(selected){if(list.length>=30)list.pop();list.push(selected)}
  const pad=Math.max(10,(l.hi-l.lo)*.025);
  view=view||{lo:Math.max(1,l.lo-pad),hi:l.hi+pad};
  view.lo=Math.max(1,view.lo);
  const x=n=>start+width*(n-view.lo)/(view.hi-view.lo);
  label(2,18,l.chrom+' · bp');
  for(let i=0;i<6;i++){
    const z=start+45+(width-90)*i/5;
    label(z-37,18,fmt(Math.round(view.lo+(z-start)*(view.hi-view.lo)/width)));
    path(`M${z} 25V${H-10}`,'#dbe6e5',svg,{'stroke-dasharray':'3 4'});
  }
  const exons=data.models.exons;
  label(2,51,exons.length?'Exons  '+(exons[0].strand==='+'?'→':'←'):'No model');
  if(exons.length)path(`M${start} 47h${width}`,'#879ba3');
  for(const exon of exons){
    const a=Math.max(start,x(exon.lo)),b=Math.min(start+width,x(exon.hi+1));
    if(b<a)continue;
    const box=node('rect',{x:a,y:39,width:Math.max(3,b-a),height:16,fill:'#254e62',rx:1},svg);
    node('title',{},box,`${fmt(exon.lo)}–${fmt(exon.hi)}`);
  }
  const clip=node('clipPath',{id:'ja-clipping'},node('defs',{},svg));
  node('rect',{x:start,y:56,width,height:H-56},clip);
  const group=node('g',{'clip-path':'url(#ja-clipping)'},svg);
  if(selected)node('rect',{x:x(selected.lo),width:Math.max(2,x(selected.hi+1)-x(selected.lo)),y:57,height:H-65,fill:'#138470',opacity:.06},group);
  const targets=[];
  for(const [i,cohort] of sets.entries()){
    const y=155+i*105;
    label(2,y-33,names[cohort.cohort]);
    label(2,y-14,fmt(cohort.eligible)+' eligible');
    path(`M${start} ${y}h${width}`,'#bacacb',group);
    for(const row of list){
      if(row.hi<view.lo||row.lo>view.hi)continue;
      const a=x(row.lo),b=x(row.hi+1),mid=(a+b)/2;
      const r=row.tracks[i],lead=row.key===selected?.key;
      const h=Math.min(84,15+Math.sqrt(b-a)*2.2);
      const known=row.reference==='pair',unknown=row.reference==='unknown';
      const color=unknown?'#767e87':known?'#324f62':'#b8471d';
      const thick=1.6+Math.log1p(100*(r.fraction||0))*1.7;
      const d=r.runs?`M${a} ${y}Q${mid} ${y-2*h} ${b} ${y}`:
        `M${mid-4} ${y-4}l8 8m0-8l-8 8`;
      const title=`${names[cohort.cohort]} · ${row.key} · ${row.reference} · ${fmt(r.runs)} / ${fmt(cohort.eligible)} eligible · ${fmt(r.reads)} reads`;
      const g=node('g',{tabindex:0,role:'button','aria-pressed':lead,'aria-label':title,'stroke-linecap':'round'},group);
      node('title',{},g,title);
      const hit=path(d,'transparent',g,{'stroke-width':12});
      if(lead)path(d,'#8cddcc',g,{'stroke-width':thick+5});
      path(d,r.runs?color:'#747f86',g,{class:'ja-line','stroke-width':thick,'stroke-dasharray':known||!r.runs?'none':unknown?'1 4':'5 4'});
      targets.push({g,hit,row,i});
      g.onfocus=g.onmouseenter=()=>{caption.textContent=title};
      g.onclick=e=>{
        const point=new DOMPoint(e.clientX,e.clientY).matrixTransform(svg.getScreenCTM().inverse());
        const matches=targets.filter(t=>t.i===i&&t.hit.isPointInStroke(point));
        if(matches.length<=1){choose(row);return}
        caption.textContent='Choose a junction ';
        for(const t of matches){
          const btn=document.createElement('button');
          btn.textContent=t.row.key;btn.onclick=()=>choose(t.row);
          caption.append(btn);
        }
      };
      g.onkeydown=e=>{
        if(e.key==='Enter'||e.key===' '){
          e.preventDefault();choose(row);el.querySelectorAll('g[aria-pressed=true]')[i]?.focus();return;
        }
        if(e.key==='Escape'){choose(null);return}
        if(!e.key.startsWith('Arrow'))return;
        e.preventDefault();
        const lane=targets.filter(t=>t.i===i).sort((p,q)=>p.row.lo-q.row.lo||p.row.hi-q.row.hi);
        const k=lane.findIndex(t=>t.g===g);
        const target=e.key==='ArrowLeft'?lane.at(k-1):e.key==='ArrowRight'?lane[(k+1)%lane.length]:targets.find(t=>t.i!==i&&t.row.key===row.key);
        target?.g.focus();
      };
    }
  }
  el.replaceChildren(svg);
  return view;
}
