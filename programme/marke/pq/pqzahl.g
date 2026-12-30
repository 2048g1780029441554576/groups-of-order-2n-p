if LoadPackage("anupq","=3.4.0")<>true then Error("ANUPQ 3.4.0 fehlt"); fi;
if LoadPackage("smallgrp")<>true then Error("SmallGrp fehlt"); fi;
SizeScreen([4000,100]);;
ANUPQData.binary:=PQAdresse;;
Alle:=function(g,klasse,schritte)
local p,a,b,datei,z,rows;
 datei:=Filename(ANUPQData.tmpdir,"class_totals");
 if IsExistingFile(datei) then RemoveFile(datei); fi;
 p:=PqStart(g); PqPCover(p:Prime:=2,ClassBound:=klasse);
 PqPGSupplyAutomorphisms(p:PcgsAutomorphisms:=true);
 a:=PqPGConstructDescendants(p:ClassBound:=klasse+Length(schritte),StepSize:=schritte,CapableDescendants:=true,PcgsAutomorphisms:=IsEmpty(ANUPQDataRecord(p).autMats));
 PqQuit(p);
 rows:=[];
 if IsExistingFile(datei) then
  for z in SplitString(StringFile(datei),"\n") do
   if z<>"" then
    b:=List(SplitString(z," "," "),Int);
    if b[1]<>Length(rows)+1 then Error("Reihenfolge"); fi;
    Add(rows,b);
   fi;
  od;
 fi;
 if a<>Sum(rows,y->y[3]) then Error("Zählersumme"); fi;
 return List([1..Length(schritte)],function(i) if i<=Length(rows) then return Concatenation([rows[i][2]],rows[i]{[4..Length(rows[i])]}); else return List([1..klasse+Length(schritte)],i->0); fi; end);
end;;
Lauf:=function(n,ids,schritte) local i,g,t;
 for i in ids do g:=SmallGroup(2^n,i); t:=Runtime();
  if PClassPGroup(g)<>2 then Error("Klasse"); fi;
  Print("OK ",i," ",JoinStringsWithSeparator(List(Flat(Alle(g,2,schritte)),String)," "),"\n"); od;
 Print("Ende\n"); end;;
