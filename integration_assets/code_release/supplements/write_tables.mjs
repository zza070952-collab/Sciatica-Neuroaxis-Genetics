import fs from 'node:fs/promises';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {FileBlob,Workbook,SpreadsheetFile} from '@oai/artifact-tool';
// Each sheet is independently exported so full pathway/leading-edge families do not compete in memory.
const root=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'../..'),tmp=path.join(root,'../tmp/final_noWB_supp'),mode=process.argv[2];
const cfg=JSON.parse(await fs.readFile(path.join(tmp,'payload.json'),'utf8'));
const ind=['Table','Worksheet','Table section','Source table','Records','Unit and scope','Statistic and correction family','Figures'];
const opts=[['Index',[{label:'Supplementary computational results',columns:ind,rows:cfg.index}]],...Object.entries(cfg.groups)];
if(mode==='baseline'){
 const w=await SpreadsheetFile.importXlsx(await FileBlob.load(process.argv[3]));const b=await w.render({sheetName:w.worksheets.items[0].name,range:'A1:F11',scale:.85});await fs.writeFile(path.join(tmp,'original_workbook_preview.png'),new Uint8Array(await b.arrayBuffer()));process.exit(0);
}
const j=Number(mode),[name,blocks]=opts[j],book=Workbook.create(),s=book.worksheets.add(name);
s.showGridLines=false;
const full=blocks.reduce((sum,b)=>sum+b.rows.length,0),maxCol=Math.max(...blocks.map(b=>b.columns.length)),starts=[];let r=0;
const letter=n=>{let t='';for(;n;n=Math.floor((n-1)/26))t=String.fromCharCode(65+(n-1)%26)+t;return t};
const by=(r,c,h,w)=>s.getRangeByIndexes(r,c,h,w);
for(const [k,b] of blocks.entries()){
 const width=b.columns.length, title=by(r,0,1,width);title.merge();title.values=[[b.label]];title.format.font={bold:true,size:12,color:'#FFFFFF',name:'Arial'};title.format.fill='#244961'; title.format.rowHeight=20;r++;
 const begin=r,head=by(r,0,1,width);head.values=[b.columns];head.format.font={bold:true,size:10,color:'#244961',name:'Arial'};head.format.fill='#DDEAF0';head.format.rowHeight=28;r++;
 for(let i=0;i<b.rows.length;i+=2000){let x=b.rows.slice(i,i+2000);by(r+i,0,x.length,width).values=x;}
 // All blocks have their own filter rather than a sheet-wide, mismatched filter.
 const t=s.tables.add('A'+(begin+1)+':'+letter(width)+(r+b.rows.length),true,'Result'+j+'Block'+k);t.style='TableStyleLight9';t.showBandedRows=false;t.showFilterButton=true;
 starts.push([b.num,b.label,begin+1,begin+2,r+b.rows.length,width]);r+=b.rows.length+2;
}
for(let c=0;c<maxCol;c++){
 const w=Math.max(13,...blocks.filter(b=>c<b.columns.length).map(b=>Math.max(String(b.columns[c]).length*.9+4,...b.rows.slice(0,25).map(v=>Math.min(49,String(v[c]??'').length*.84+2)))));
 s.getRangeByIndexes(0,c,1,1).format.columnWidth=Math.min(55,w);
}
s.freezePanes.freezeRows(2);book.recalculate();
await fs.mkdir(path.join(tmp,'sheets'),{recursive:true});
const p=path.join(tmp,'sheets','sheet'+j);let blob=await book.render({sheetName:name,range:'A1:'+letter(Math.min(maxCol,5))+'9',scale:.8});await fs.writeFile(p+'.png',new Uint8Array(await blob.arrayBuffer()));
const out=await SpreadsheetFile.exportXlsx(book);await out.save(p+'.xlsx');await fs.writeFile(p+'.json',JSON.stringify({name,starts,j,records:full}));console.log(j,name,full);
