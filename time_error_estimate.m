function c=time_error_estimate(p1,p2,p3,p4,p5,p6)
x0=-4;xn=4;M=2^6;
h=(xn-x0)/M;

N1=2^11;
N2=2^10;
N3=2^9;
N4=2^8;
N5=2^7;
N6=2^6;

% p1=solve_nonlinear_equations(M,N1);p2=solve_nonlinear_equations(M,N2);
% p3=solve_nonlinear_equations(M,N3);p4=solve_nonlinear_equations(M,N4);
% p5=solve_nonlinear_equations(M,N5);p6=solve_nonlinear_equations(M,N6);
P1=disp_densty_function(p1,M,N1);P2=disp_densty_function(p2,M,N2);
P3=disp_densty_function(p3,M,N3);P4=disp_densty_function(p4,M,N4);
P5=disp_densty_function(p5,M,N5);P6=disp_densty_function(p6,M,N6);



t=1;
kappa12=t/N2;
kappa13=t/N3;
kappa14=t/N4;
kappa15=t/N5;
kappa16=t/N6;

n12=N2;%0-N2
tn=n12*kappa12;%时刻
t1=round(N1*tn/t);%精确解
t2=round(N2*tn/t);%数值解
% e1=P1(:,t1);
% e2=P2(:,t2);
E12=abs(P1(:,:,t1)-P2(:,:,t2));
e12=sqrt(sum(sum(E12.*E12))*h^2)



n13=N3;%0-N3
tn=n13*kappa13;
t1=round(N1*tn/t);
t3=round(N3*tn/t);
E13=abs(P1(:,:,t1)-P3(:,:,t3));
e13=sqrt(sum(sum(E13.*E13))*h^2)


n14=N4;%0-N4
tn=n14*kappa14;
t1=round(N1*tn/t);
t4=round(N4*tn/t);
E14=abs(P1(:,:,t1)-P4(:,:,t4));
e14=sqrt(sum(sum(E14.*E14))*h^2)


n15=N5;%0-N5
tn=n15*kappa15;
t1=round(N1*tn/t);
t5=round(N5*tn/t);
E15=abs(P1(:,:,t1)-P5(:,:,t5));
e15=sqrt(sum(sum(E15.*E15))*h^2)

n16=N6;%0-N6
tn=n16*kappa16;
t1=round(N1*tn/t);
t6=round(N6*tn/t);
E16=abs(P1(:,:,t1)-P6(:,:,t6));
e16=sqrt(sum(sum(E16.*E16))*h^2)

e12=log(e12);
e13=log(e13);
e14=log(e14);
e15=log(e15);
e16=log(e16);

kappa12=log(kappa12);
kappa13=log(kappa13);
kappa14=log(kappa14);
kappa15=log(kappa15);
kappa16=log(kappa16);

c1=(e12-e13)/(kappa12-kappa13);
c2=(e13-e14)/(kappa13-kappa14);
c3=(e14-e15)/(kappa14-kappa15);
c4=(e15-e16)/(kappa15-kappa16);

c=[c4,c3,c2]; %L2 rate 

a=[kappa13,kappa14,kappa15,kappa16];
b=[e13,e14,e15,e16];
plot(a,b,'r*--')
%在当前坐标区中添加一条具有斜率 m 和截距 b 的参考线。
refline(1,-2);
legend('L2 Error','Slope=1','Location','southeast');
xlabel('log (kappa)')
ylabel('log (e)')

end

