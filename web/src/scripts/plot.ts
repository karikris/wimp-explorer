export type Point={summary_eligible?:boolean,family_overlay?:boolean,family_relationship?:string,annotation_match?:string,observation_id:string,dataset_id:string,species:string,dataset_type?:string,feature_id:string,protein_group?:string,p?:number|null,q?:number|null,source_sheet?:string,test_rule?:string,effect_origin?:string,source_json?:{source_sheet?:string,n_sig?:number|string,protein_group?:string},source_identifier?:string,source_feature_description?:string|null,gene_ids:string[],mapping_methods:string[],mapping_review_required?:boolean,mapping_review_status?:string,mapping_review_note?:string,arabidopsis_annotations?:string[],effect:number|null,effect_semantics:string,effect_display_eligible?:boolean,status:string,m:number|null,bs:number|null,m_se:number|null,bs_se:number|null,metric:string,sample_design:string,n_m:number|null,n_bs:number|null,sample_unit:string,significance:string,detail:string,clipped:boolean,contributes_to_summary:boolean,source_file:string,source_row:number,cluster:string};

type EffectPoint = Point & {effect:number};

export function datasetPoints(points:Point[]):EffectPoint[]{
 return points.filter((p):p is EffectPoint=>p.effect!==null && Number.isFinite(p.effect));
}

// Place colliding marks vertically so their x positions retain the source effects.
export function positionDots(points:Point[], x:(effect:number)=>number, diamondX:number|null){
 const marks=datasetPoints(points).map(point=>({point,x:x(point.effect),dy:0}));
 const lastX:number[]=[];
 let maxOffset=0;
 for(const mark of [...marks].sort((a,b)=>a.x-b.x)){
  let lane=diamondX!==null && Math.abs(diamondX-mark.x)<14?1:0;
  while(lastX[lane]!==undefined && mark.x-lastX[lane]<12)lane++;
  lastX[lane]=mark.x;
  mark.dy=(lane%2?-1:1)*Math.ceil(lane/2)*12;
  maxOffset=Math.max(maxOffset,Math.abs(mark.dy));
 }
 return {marks,height:2*(maxOffset+8)};
}
