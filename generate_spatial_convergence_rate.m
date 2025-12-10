function c=generate_spatial_convergence_rate(P,P1,P2,P3,P4,P5)
%求空间收敛阶
%半隐半显 %时间分划
N= 2^14;
%空间分划
M= 2^10; 
M1= 2^9; 
M2= 2^8; 
M3= 2^7; 
M4= 2^6; 
M5=2^5;

% P=generate_numerical_solution2(N,M);
% P1=generate_numerical_solution2(N,M1);
% P2=generate_numerical_solution2(N,M2);
% P3=generate_numerical_solution2(N,M3);
% P4=generate_numerical_solution2(N,M4);
% P5=generate_numerical_solution2(N,M5); 


P=P';P1=P1';P2=P2';P3=P3';P4=P4';P5=P5';
x0= -6; xm= 6;

h1=(xm-x0)/M1;
h2=(xm-x0)/M2;
h3=(xm-x0)/M3;
h4=(xm-x0)/M4;
h5=(xm-x0)/M5;

[e15,e14,e13,e12,e11]=error_estimate(P,P1,P2,P3,P4,P5,h1,h2,h3,h4,h5,M5,N)

e15=log(e15);
e14=log(e14);
e13=log(e13);
e12=log(e12);
e11=log(e11);

h1=log(h1);
h2=log(h2);
h3=log(h3);
h4=log(h4);
h5=log(h5);
a=[h2,h3,h4,h5];
b=[e12,e13,e14,e15];
c=(e11-e12)/(h1-h2);
c1=(e12-e13)/(h2-h3);
c2=(e13-e14)/(h3-h4);
c3=(e14-e15)/(h4-h5);
c=[c3,c2,c1,c] ;%L2 rate 
figure
plot(a,b,'r*--')
%在当前坐标区中添加一条具有斜率 m 和截距 b 的参考线。
refline(2,-3);
legend('L2 Error','Slope=2','Location','southeast');
xlabel('log (h)')
ylabel('log (e)')
end