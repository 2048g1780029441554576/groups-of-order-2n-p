LoadPackage("smallgrp");;
# Matrizen sind Spalten, GAP operiert rechts. Die Konjugation s^t entspricht T S T^-1.
dir:="daten/rahmen/op/";;
part:="dir";;
inp:=InputTextFile(Concatenation(dir,"dir.in"));;
out:=OutputTextFile(Concatenation(dir,"paar.",part),false);;
SetPrintFormattingStatus(out,false);
XorT:=[[0]];; for i in [0..8] do for v in XorT do Append(v,v+2^i);od; Append(XorT,List(XorT,v->Concatenation(v{[2^i+1..2^(i+1)]},v{[1..2^i]})));od;
PermSp:=function(g)
 local v,x;
 v:=[0];
 for x in g do Append(v,List(v,y->XorT[y+1][x+1]));od;
 return PermList(v{[2..Length(v)]});
end;;
Unsp:=function(x,d)
 return Concatenation(List([0..d-1],i->Concatenation(" ",String((2^i)^x))));
end;;
GenCl:=function(q)
 local d,p,s,t,m,B,C,H,j,i,o,h,x,g,cc,a,r;
 p:=q[1];m:=q[2];d:=q[3];o:=q[4];
 s:=PermSp(q{[5..d+4]});t:=PermSp(q{[5+d..2*d+4]});
 B:=Group(List([2..(Length(q)-4)/d-1],i->PermSp(q{[5+i*d..4+(i+1)*d]})));
 if Size(B)<>o or t^m<>() then Error("Blöcke");fi;
 C:=Centralizer(B,t);cc:=ConjugacyClasses(C);
 if Sum(cc,Size)<>Size(C) then Error("Zentralisator");fi;
 PrintTo(out,p," ",m," ",d," ",Size(C)," ",Length(cc),Unsp(s,d),Unsp(t,d),"\n");
 for h in cc do
  g:=Representative(h);a:=1;
  if p>1 then a:=First([1..p-1],j->s^g=s^j);fi;
  PrintTo(out,a," ",Size(h),Unsp(g,d),"\n");
 od;
end;;
while not IsEndOfStream(inp) do
 line:=ReadLine(inp); if line=fail then break;fi;
 GenCl(List(SplitString(line," \n"),Int));
od;
CloseStream(out);;
QUIT;
