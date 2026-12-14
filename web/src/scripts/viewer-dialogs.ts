import {lazy} from 'react';
import type {MsaViewModel} from 'react-msaview';
import {goTo as navigate} from '@wimp/viewer-navigator';

export const goTo:(model:MsaViewModel,text:string)=>boolean=navigate;
export const ExportSvgDialog=lazy(()=>import('@wimp/viewer-export'));
