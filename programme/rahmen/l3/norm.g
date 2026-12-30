LoadPackage("smallgrp");;
# Matrizen sind Spalten, GAP operiert rechts. Die Konjugation s^t entspricht T S T^-1.
dir:="daten/rahmen/l3/";;
part:="norm";;
inp:=InputTextFile(Concatenation(dir,"norm.in"));;
out:=OutputTextFile(Concatenation(dir,"paar.",part),false);;
SetPrintFormattingStatus(out,false);
XorT:=[[0]];; for i in [0..9] do for v in XorT do Append(v,v+2^i);od; Append(XorT,List(XorT,v->Concatenation(v{[2^i+1..2^(i+1)]},v{[1..2^i]})));od;
PermSp:=function(g)
 local v,x;
 v:=[0];
 for x in g do Append(v,List(v,y->XorT[y+1][x+1]));od;
 return PermList(v{[2..Length(v)]});
end;;
Unsp:=function(x,d)
 return Concatenation(List([0..d-1],i->Concatenation(" ",String((2^i)^x))));
end;;
NormCl:=function(q)
 local n,d,o,B,l,x,s,p,a,cc,g;
 p:=q[1];l:=2;if p in [7,17] then l:=3;fi;
 d:=q[l+1];o:=q[l+2];l:=l+2;
 s:=PermSp(q{[l+1..l+d]});l:=l+d;
 B:=Group(List([0..(Length(q)-l)/d-1],i->PermSp(q{[l+i*d+1..l+(i+1)*d]})));
 if Size(B)<>o then Error("Ordnung");fi;
 cc:=ConjugacyClasses(B);
 if Sum(cc,Size)<>o then Error("B");fi;
 PrintTo(out,"P ",Length(cc),"\n");
 for x in cc do
  g:=Representative(x);a:=First([1..p-1],i->s^g=s^i);
  PrintTo(out,a," ",Size(x),Unsp(g,d),"\n");
 od;
end;;
while not IsEndOfStream(inp) do
 line:=ReadLine(inp); if line=fail then break;fi;
 NormCl(List(SplitString(line," \n"),Int));
od;
CloseStream(out);;
QUIT;
