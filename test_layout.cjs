// Browser regression tests. Only generated numbers are embedded in this fixture.
const {chromium} = require("playwright-core");
const fs = require("node:fs");
const assert = require("node:assert/strict");

function fixture(id, factor) {
  const lens = {}, quality = {};
  const rows = ["BC01", "BC02", "BC03", "BC04", "Unclassified"].map((barcode,i)=>{
    const reads = [100,200,300,400,50][i]*factor, bases = 1200*reads;
    lens[barcode]=[0,0,reads,0,0,0,0,0,0,0];
    quality[barcode]=[0,bases/10,bases/10,bases*.8];
    return {barcode,reads,bases,median_bp:1200,n50_bp:1200,reads_lt_1kb:0,
            q20_bases:bases*.9,q30_bases:bases*.8};
  });
  lens.Total=[0,0,1050*factor,0,0,0,0,0,0,0];
  const checks=rows.slice(0,4).map(({barcode,reads})=>({barcode,metric:"reads",
    observed:reads,reported:reads,compared:reads,status:"Match"}));
  return {id,title:"Synthetic experiment "+id,demo:true,rows,lens,quality,checks};
}
const markup=fs.readFileSync("dashboard-template.html","utf8");
const html=runs=>markup.replace("__HNAP_PAYLOAD__",Buffer.from(JSON.stringify(runs)).toString("base64"));
// The workspace opens from disk. Only artificial QC records are used here.
async function testWorkspace(browser){
 const path=require("node:path"), os=require("node:os");
 const url=p=>require("node:url").pathToFileURL(p).href;
 const root=fs.mkdtempSync(path.join(os.tmpdir(),"hnap-test-"));
 try{
  const run=path.join(root,"demo");
  require("node:child_process").execFileSync("python3",["qc.py","--demo","--out",run]);
  const files=["summary.csv","profiles.csv","run-manifest.json"].map(n=>path.join(run,n));
  const changed=path.join(root,"summary.csv");
  fs.writeFileSync(changed,fs.readFileSync(files[0],"utf8")+"\n");
  const preview=path.join(root,"preview.html");
  require("node:child_process").execFileSync("python3",["workspace.py","--run","Trial",run,"--out",preview]);
  for(const width of [320,390,768,1440]){
   const page=await browser.newPage({viewport:{width,height:900}});
   page.setDefaultTimeout(6000);
   const errors=[];
   page.on("pageerror",err=>errors.push(err.message));
   page.on("request",req=>{if(/^https?:/.test(req.url()))errors.push("External request")});
   const check=async state=>{
    const issues=await page.evaluate(()=>{
     const list=[];
     if(document.documentElement.scrollWidth>innerWidth+1)list.push("page overflow");
     for(const el of document.querySelectorAll("button,.tile,.card,nav,input:not([type=file])")){
      if(el.clientWidth && el.scrollWidth>el.clientWidth+2)list.push("clipped "+el.id);
     }
     return list;
    });
    assert.deepEqual([...errors,...issues],[],width+" "+state+" "+[...errors,...issues].join(", "));
    await page.screenshot({path:"layout-screens/"+width+"-workspace-"+state+".png",fullPage:true});
    console.log("PASS workspace",width,state);
   };
   await page.goto(url(preview));
   await page.waitForSelector("#tiles strong");
   assert.equal(await page.textContent("#tiles strong"),"1,000");
   await check("overview");
   await page.click('[data-id="BC04"]');
   assert.equal(await page.textContent("#tiles strong"),"84");
   await page.click("#tabReport");
   assert.match(await page.innerText("#report"),/1,000 reads/);
   await check("report");
   await page.click("#tabNotes");
   const note="Example </script> & $& observation";
   await page.fill("#memo",note);
   await page.click("#addProject");
   await page.fill("#name","New project");
   await page.click("#confirm");
   await page.waitForSelector("#empty");
   await page.click("#emptyImport");
   await page.fill("#name","Test import");
   await page.setInputFiles("#files",files);
   await check("import");
   await page.click("#confirm");
   await page.waitForSelector("#tiles strong");
   assert.equal(await page.textContent("#tiles strong"),"1,000");
   await page.click("#importRun");
   await page.fill("#name","Second copy");
   await page.setInputFiles("#files",files);
   await page.click("#confirm");
   await page.waitForSelector("#problem:not(:empty)");
   assert.match(await page.textContent("#problem"),/already in this project/);
   await page.click("#cancel");
   await page.click("#importRun");
   await page.fill("#name","Changed table");
   await page.setInputFiles("#files",[changed,...files.slice(1)]);
   await page.click("#confirm");
   await page.waitForSelector("#problem:not(:empty)");
   assert.match(await page.textContent("#problem"),/summary.csv differs/);
   await page.click("#cancel");
   await page.selectOption("#group","BC03");
   await page.click("#tabReport");
   const pending=page.waitForEvent("download");
   await page.click("#save");
   const snapshot=path.join(root,"saved-"+width+".html");
   await (await pending).saveAs(snapshot);
   await page.goto(url(snapshot));
   await page.waitForSelector("#report h2");
   assert.equal(await page.textContent("#projectName"),"New project");
   assert.equal(await page.textContent("#run option:checked"),"Test import");
   await page.click("#tabOverview");
   assert.equal(await page.inputValue("#group"),"BC03");
   assert.equal(await page.textContent("#tiles strong"),"316");
   console.log("PASS changed CSV rejected and saved view restored",width);
   await page.click(".project:first-child");
   assert.equal(await page.locator(".project").count(),2);
   await page.click("#tabNotes");
   assert.equal(await page.inputValue("#memo"),note);
   await page.click(".project:last-child");
   await page.click("#tabNotes");
   assert.equal(await page.inputValue("#memo"),"");
   await page.click("#remove");
   await page.click("#confirm");
   await page.waitForSelector("#empty");
   await page.click("#removeProject");
   await page.click("#confirm");
   assert.equal(await page.locator(".project").count(),1);
   assert.deepEqual(errors,[]);
   console.log("PASS workspace save, reopen and remove",width);
   await page.close();
  }
 }finally{fs.rmSync(root,{recursive:true,force:true})}
}

async function main(){
 const browser=await chromium.launch({channel:"chrome",headless:true});
 fs.mkdirSync("layout-screens",{recursive:true});
 try {
  for (const width of [320,390,768,1440]){
   const page=await browser.newPage({viewport:{width,height:900}});
   page.setDefaultTimeout(6000);
   const errors=[];
   page.on("pageerror",e=>errors.push(e.message));
   await page.route("**/*",route=>route.abort());
   const check=async state=>{
    const issues=await page.evaluate(()=>{
     const out=[];
     if(document.documentElement.scrollWidth>innerWidth+1)out.push("page overflow");
     const nodes=[...document.querySelectorAll("button,select,article,.bin b,.bin span,.studyrow b,.diff,.rname,nav")];
     for(const item of nodes){
       if(!item.getClientRects().length)continue;
       if(item.scrollWidth>item.clientWidth+2 && item.clientWidth)
         out.push("clipped: "+item.textContent.trim().slice(0,30));
     }
     const rects=[...document.querySelectorAll("nav button,.tiles article,.plots .panel")].filter(x=>x.offsetWidth).map(x=>x.getBoundingClientRect());
     for(let i=0;i<rects.length;i++)for(const b of rects.slice(i+1)){
       const a=rects[i];
       if(Math.min(a.right,b.right)>Math.max(a.left,b.left)+1 &&
          Math.min(a.bottom,b.bottom)>Math.max(a.top,b.top)+1)out.push("overlap");
     }
     return out;
    });
    await page.screenshot({path:"layout-screens/"+width+"-"+state+".png",fullPage:true});
    assert.deepEqual([...errors,...issues],[],width+" "+state+" "+[...errors,...issues].join(", "));
    console.log("PASS",width,state);
   };
   await page.setContent(html({runs:[fixture("A",1),fixture("B",2)]}));
   await page.waitForSelector(".studyrow");
   await check("study");
   await page.selectOption("#baseline","1");
   await page.selectOption("#measure","q30_pct");
   await page.check("#studyUn");
   await check("percentages");
   await page.click('[data-index="0"]');
   assert.equal(await page.textContent("article strong"),"1,050");
   await check("overview");
   await page.uncheck("#unclassified");
   await page.click('[data-unit="bases"]');
   await page.selectOption("#group","BC04");
   assert.equal(await page.textContent("article strong"),"400");
   await check("focused");
   const download=page.waitForEvent("download");
   await page.click("#export");
   assert.match(fs.readFileSync(await (await download).path(),"utf8"),/BC04,400,/);
   await page.click("#comparison");
   assert.match(await page.textContent(".notice"),/4 of 4/);
   await check("comparison");
   await page.click("#study");
   await page.waitForSelector(".studyrow");
   await page.close();
   const single=await browser.newPage({viewport:{width,height:900}});
   await single.setContent(html(fixture("Single",1)));
   assert.equal(await single.isVisible("#study"),false);
   assert.equal(await single.textContent("article strong"),"1,000");
   assert.equal(await single.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),true);
   await single.close();
   console.log("PASS",width,"single-run");
  }
  await testWorkspace(browser);
 } finally {await browser.close();}
}
main().catch(e=>{console.error(e);process.exitCode=1});
