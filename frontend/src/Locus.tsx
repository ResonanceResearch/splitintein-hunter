import type {Protein,Fragment,Detail} from './types';
export function Locus({proteins,highlight=[],onSelect}:{proteins:Protein[];highlight?:number[];onSelect:(p:Protein)=>void}){
 if(!proteins.length) return <p className="muted">No annotated features in this region.</p>;
 const features=proteins.flatMap(p=>(p.segments?.length?p.segments:[{start:p.start,end:p.end}]).map((segment,i)=>({...p,...segment,segmentIndex:i})));
 const lo=Math.min(...features.map(p=>p.start)),hi=Math.max(...features.map(p=>p.end)),span=Math.max(1,hi-lo);
 const x=(n:number)=>30+(n-lo)/span*940;
 const shown=features.filter(p=>p.source==='ANNOTATED CDS'||highlight.includes(p.id));
 return <div className="locus-scroll"><svg viewBox="0 0 1000 150" role="img" aria-label={`Genomic locus, ${lo+1} to ${hi} nucleotides`}>
 <line x1="30" x2="970" y1="67" y2="67" stroke="#b8c7c1"/>
 {[0,.25,.5,.75,1].map(t=><g key={t}><line x1={30+t*940} x2={30+t*940} y1="105" y2="110" stroke="#82958e"/><text x={30+t*940} y="128" textAnchor="middle" className="svg-label">{Math.round(lo+t*span+1).toLocaleString()}</text></g>)}
 {shown.map((p,i)=>{const a=x(p.start),b=x(p.end),w=Math.max(b-a,4),y=i%2?55:50,tip=Math.min(10,w/3),active=highlight.includes(p.id);return <g key={`${p.id}-${p.segmentIndex}`} onClick={()=>onSelect(proteins.find(original=>original.id===p.id)!)} onKeyDown={e=>{if(e.key==='Enter')onSelect(proteins.find(original=>original.id===p.id)!)}} tabIndex={0} role="button" aria-label={p.locus_tag} className="gene"><title>{p.locus_tag}: {p.product}; {p.source}; {p.start+1}–{p.end}</title><path d={p.strand===-1?`M${a+tip},${y} H${a+w} V${y+26} H${a+tip} L${a},${y+13}Z`:`M${a},${y} H${a+w-tip} L${a+w},${y+13} L${a+w-tip},${y+26} H${a}Z`} fill={active?'#297764':'#b8c9c2'} stroke={p.source==='ANNOTATED CDS'?'none':'#a47722'} strokeDasharray="3 2"/>{(active||w>=35)&&<text x={a+w/2} y={i%2?98:36} textAnchor="middle" className="svg-label">{p.locus_tag.length>18?`ORF ${p.id}`:p.locus_tag}</text>}</g>})}
 </svg></div>
}
export function Reconstruction({proteins,fragments}:{proteins:Protein[];fragments:Fragment[]}){
 const max=Math.max(...proteins.map(p=>p.sequence.length),1),scale=730/max;
 return <svg viewBox="0 0 1000 180" role="img" aria-label="Alignment-derived fragment intervals">
 {proteins.map((p,i)=><g key={p.id}><text x="12" y={36+i*53} className="svg-label">{i===2?'Comparator':p.locus_tag}</text><rect x="180" y={20+i*53} width={p.sequence.length*scale} height="24" fill="#d6dfda" rx="2"/>{fragments.filter(f=>f.protein_id===p.id).map(f=><g key={f.kind}><rect x={180+f.start*scale} y={20+i*53} width={(f.end-f.start)*scale} height="24" fill={f.kind.startsWith('Int')?'#c9a15b':'#297764'}/><title>{f.kind}: amino acids {f.start+1}–{f.end} (inferred)</title></g>)}<text x={190+p.sequence.length*scale} y={36+i*53} className="svg-label">{p.sequence.length} aa</text></g>)}
 </svg>
}

export function CandidateLoci({d,onSelect}:{d:Detail;onSelect:(p:Protein)=>void}){
 const ids=[d.candidate.protein_a_id,d.candidate.protein_b_id];
 if(d.candidate.distance<=20000)return <Locus proteins={d.neighborhood} highlight={ids} onSelect={onSelect}/>;
 return <><p>Two local windows shown separately; {d.candidate.distance.toLocaleString()} nt separate the coding regions. The gap between panels is not drawn to scale.</p>{ids.map(id=>{const anchor=d.proteins.find(p=>p.id===id)!;const nearby=d.neighborhood.filter(p=>(p.segments||[{start:p.start,end:p.end}]).some(part=>part.end>=anchor.start-3000&&part.start<=anchor.end+3000));return <div key={id}><h3>{anchor.locus_tag}</h3><Locus proteins={nearby} highlight={ids} onSelect={onSelect}/></div>})}</>;
}
