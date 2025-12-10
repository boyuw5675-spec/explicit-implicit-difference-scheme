function c=generate_temporal_convergence_rate(P1,P2,P3,P4,P5,P6)
%求空间收敛阶
%空间分划
% M= 2^8;
% %时间分划
% N1=2^16; 
% N2= 2^14; 
% N3= 2^13; 
% N4= 2^12; 
% N5= 2^11; 

M= 2^10;
%时间分划
N1=2^14; 
N2= 2^13; 
N3= 2^12; 
N4= 2^11; 
N5= 2^10; 
N6= 2^9; 

% P1=generate_numerical_solution2(N1,M);
% P2=generate_numerical_solution2(N2,M);
% P3=generate_numerical_solution2(N3,M);
% P4=generate_numerical_solution2(N4,M);
% P5=generate_numerical_solution2(N5,M);
% P6=generate_numerical_solution2(N6,M);

P1=P1';P2=P2';P3=P3';P4=P4';P5=P5';P6=P6';
x0= -6; xm= 6;

h=(xm-x0)/M;
[e16,e15,e14,e13,e12]=temporal_error_estimate(P1,P2,P3,P4,P5,P6,N1,N2,N3,N4,N5,N6,h)

e16=log(e16);
e15=log(e15);
e14=log(e14);
e13=log(e13);
e12=log(e12);
t=1;
kappa12=t/N2;
kappa13=t/N3;
kappa14=t/N4;
kappa15=t/N5;kappa16=t/N6;
kappa12=log(kappa12);
kappa13=log(kappa13);
kappa14=log(kappa14);
kappa15=log(kappa15);kappa16=log(kappa16);
a=[kappa13,kappa14,kappa15,kappa16];
b=[e13,e14,e15,e16];
c1=(e12-e13)/(kappa12-kappa13);
c2=(e13-e14)/(kappa13-kappa14);
c3=(e14-e15)/(kappa14-kappa15);
c4=(e15-e16)/(kappa15-kappa16);
c=[c1,c2,c3,c4] ;%L2 rate 
figure
plot(a,b,'r*--')
%在当前坐标区中添加一条具有斜率 m 和截距 b 的参考线。
refline(1,-4);
legend('L2 Error','Slope=1','Location','southeast');
xlabel('log (kappa)')
ylabel('log (e)')
end