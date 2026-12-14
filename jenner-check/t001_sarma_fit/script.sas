OPTIONS LINESIZE=72;
TITLE 'PSA-NSA mixtures: SAR-SMA';

data step1; infile indata dlm=','; input EV1 PopDen2 tr_PopDen2 tr_Respira tr_Medin new_id; 
if new_id='.' then delete;
y=tr_Respira;
sid=new_id;
run;
proc standard data=step1 out=step1(replace=yes) mean=0; var y; run;
proc means noprint; var y; output out=outn n=n; run;
data outn(replace=yes); set outn(keep=n); run;
proc univariate data=step1 normal; var y; run;

data swmo; infile sparseij dlm=','; input NEW_ID NID WEIGHT;
if new_id='.' then delete;
sid=new_id;
weight=1;
drop NEW_ID;
run;
data swm; set swmo(keep=sid); set swmo(keep=nid); set swmo(keep=weight); run;

proc spatialreg data=step1 Wmat=swm corrb; model y = /type=SAR; spatialid sid; run;
ods trace on;
proc spatialreg data=step1 Wmat=swm corrb; model y = /type=SARMA; spatialid sid; output out=outsar pred=yhat resid=yr; 
ods output parameterestimates=outparms;
run;
ods trace off;
proc transpose data=outparms out=outsa prefix=rho; var estimate; run;
data outsa(replace=yes); set outsa; rho=rho2; theta=rho3; drop rho1-rho4 _name_; run;
proc print data=outsa; run;

data outsar(replace=yes); set outsar(keep=y); set outsar(keep=yhat); run;
data sparseij; set swm(keep=sid nid); run;
