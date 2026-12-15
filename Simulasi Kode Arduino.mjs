import init from 'gnuplot-wasm';
import fs from 'node:fs';
import sharp from 'sharp';
const gp=await init();
const v=gp._gnuplot.FS;
for (const f of ['kipas.dat','galat.dat','euler.dat']) v.writeFile(f,fs.readFileSync(f));
v.writeFile('plot.gp','web=1\n'+fs.readFileSync(new URL('./plot.gp',import.meta.url),'utf8'));
const result=gp.exec('plot.gp');
console.log(gp.version(),result);
if(result.exitCode)process.exit(1);
for(let i=2;i<=5;i++){
 const name='grafik'+i;
 const svg=v.readFile(name+'.svg',{encoding:'utf8'});
 fs.writeFileSync(name+'.svg',svg);
 await sharp(Buffer.from(svg),{density:180}).flatten({background:'white'}).png().toFile(name+'.png');
}
