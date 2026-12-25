"use strict";
const offline = window.fgtExamples;
const byId = id => document.getElementById(id);
const elem = (tag, text) => {const n = document.createElement(tag); n.textContent = text; return n;};
let selected = 0, seq = 0, result = null, examples = [];
function clearReview(){
  seq++; result = null; byId("results").hidden = true;
  byId("notes-input").value = ""; byId("state").textContent = "";
  byId("compare").disabled = false;
}
function selectPair(i){
  clearReview(); selected = i;
  for(const id of ["scan","referral"]) byId(id).value = examples[i][id];
  [...byId("examples").children].forEach((b,j)=>b.setAttribute("aria-pressed",String(i===j)));
  compare();
}
function progress(){
  const all = [...document.querySelectorAll(".item select")];
  byId("progress").textContent = all.length ? all.filter(x=>x.value).length + " of " + all.length + " rows reviewed" : "Manual review required";
}
function render(r){
  result = r;
  byId("results").hidden = false;
  byId("notes").replaceChildren(...r.notes.map(t=>elem("p",t)));
  byId("scope").textContent = r.scope + " Check measurements, timing and laterality manually.";
  const rows = byId("rows"); rows.replaceChildren();
  for(const f of r.rows){
    const row=elem("div",""); row.className="item"+(["Negative finding","Same code and status"].includes(f.kind)?" same":"");
    const term=elem("div",""); term.append(elem("em",f.kind),elem("b",f.label),elem("small",f.id)); row.append(term);
    for(const k of ["scan","referral"]){
      const entry=f[k], cell=elem("div","");
      cell.append(elem("small",k.toUpperCase()),elem("b",entry ? entry.status : "No exact match"));
      if(entry) cell.append(elem("span",entry.evidence.join(" · ")));
      row.append(cell);
    }
    const sel=elem("select",""); sel.setAttribute("aria-label","Review "+f.label);
    for(const t of ["","Update referral","Keep wording","Check with team","Extraction error"]){
      const opt=elem("option", t || "Unreviewed"); opt.value=t; sel.append(opt);
    }
    sel.onchange=progress; row.append(sel); rows.append(row);
  }
  byId("state").textContent = r.rows.length + " coded findings across both texts";
  progress();
}
async function compare(){
  clearReview();
  const body = {scan:byId("scan").value.trim(),referral:byId("referral").value.trim()};
  if(!body.scan || !body.referral){byId("state").textContent="Enter both texts."; return;}
  const n = seq; byId("compare").disabled=true;
  byId("state").textContent="Comparing…";
  try{
    let r;
    if(offline) r = examples[selected].result;
    else{
      const resp=await fetch("/api/review",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(body)});
      if(!resp.ok) throw Error("Check input length and the local service.");
      r=await resp.json();
    }
    if(seq===n) render(r);
  }catch(e){if(seq===n) byId("state").textContent=e.message;}
  finally{if(seq===n) byId("compare").disabled=false;}
}
function save(){
  if(!result) return;
  const choices=[...document.querySelectorAll(".item select")];
  const lines=["Fetal Genetic Triage | Synthetic review notes | Research only","Imaging report",byId("scan").value,
    "Draft referral",byId("referral").value,"",result.scope,...result.notes];
  result.rows.forEach((f,i)=>lines.push([f.id,f.label,f.kind,f.scan?.status||"unmatched",f.referral?.status||"unmatched",choices[i].value||"Unreviewed"].join(" | ")));
  lines.push("",byId("notes-input").value,byId("credit").textContent);
  const a=elem("a","");a.href=URL.createObjectURL(new Blob([lines.join("\n")],{type:"text/plain"}));
  a.download="FGT_synthetic_review.txt";a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1500);
}
async function start(){
  byId("save").onclick=save;byId("compare").onclick=compare;
  if(offline){
    byId("triage").hidden=true;byId("compare").hidden=true;
    byId("intro").textContent="Four fixed synthetic pairs, processed with the local rules engine. Check each flag against the original texts. Save notes before switching examples. No information is sent or stored online.";
    examples=offline.pairs;byId("credit").textContent=offline.credit;
  }else{
    examples=await (await fetch("/api/review/examples")).json();
    byId("credit").textContent=(await (await fetch("/api/config")).json()).attribution;
  }
  for(const id of ["scan","referral"]){
    byId(id).readOnly=!!offline;
    byId(id).oninput=()=>{clearReview(); for(const b of byId("examples").children) b.setAttribute("aria-pressed","false");};
  }
  examples.forEach((e,i)=>{const b=elem("button",e.title);b.onclick=()=>selectPair(i);byId("examples").append(b);});
  selectPair(0);
}
start().catch(e=>{byId("state").textContent="Could not load examples. "+e.message;});
