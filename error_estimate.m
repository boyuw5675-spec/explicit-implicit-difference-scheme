function c=error_estimate(P1,P2,P3,P4)
N=2^5;
M=2^2;



% P1=Copy_of_solve_nonlinear_equations(16*M,N);
% P2=Copy_of_solve_nonlinear_equations(8*M,N);
% P3=Copy_of_solve_nonlinear_equations(4*M,N);
% P4=Copy_of_solve_nonlinear_equations(2*M,N);
% P5=solve_nonlinear_equations(M,N);
P1=disp_densty_function(P1,16*M,1);
P2=disp_densty_function(P2,8*M,1);
P3=disp_densty_function(P3,4*M,1);
P4=disp_densty_function(P4,2*M,1);


x0=-1;xn=1;


h1=(xn-x0)/(8*M);%e12
h2=(xn-x0)/(4*M);%e13
h3=(xn-x0)/(2*M);%e14
% h4=(xn-x0)/M;%e14

for i=1:8*M+1
    for j=1:8*M+1
        E1(i,j)=abs(P1(2*i-1,2*j-1)-P2(i,j));
    end
end
e12=sqrt(sum(sum(E1.*E1))*h1^2)
e12=log(e12);

%P1-P3
for i=1:4*M+1
    for j=1:4*M+1
        E2(i,j)=abs(P1(4*i-3,4*j-3)-P3(i,j));
    end
end
e13=sqrt(sum(sum(E2.*E2))*h2^2)
e13=log(e13);

%P1-P4
for i=1:2*M+1
    for j=1:2*M+1
        E3(i,j)=abs(P1(8*i-7,8*j-7)-P4(i,j));
    end
end
e14=sqrt(sum(sum(E3.*E3))*h3^2)
e14=log(e14);

% %P1-P5
% for i=1:M+1
%     for j=1:M+1
%         E4(i,j)=abs(P1(16*i-15,16*j-15)-P5(i,j));
%     end
% end
% e15=sqrt(sum(sum(E4.*E4))*h4^2)
% e15=log(e15);


h1=log(h1);%e12
h2=log(h2);%e13
h3=log(h3);%e14
% h4=log(h4);%e15

c1=(e12-e13)/(h1-h2);
c2=(e13-e14)/(h2-h3);
% c3=(e14-e15)/(h3-h4);
c=[c2,c1] ;%L2 rate 

a=[h3,h2,h1];
b=[e14,e13,e12];
plot(a,b,'r*--')
%在当前坐标区中添加一条具有斜率 m 和截距 b 的参考线。
refline(2,-1);
legend('L2 Error','Slope=2','Location','southeast');
end