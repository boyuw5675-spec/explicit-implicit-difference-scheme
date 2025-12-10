function P=solve_nonlinear_equations(M,N)
%p0为非线性方程的 M=2^7; N=2^10; M=2^6;N=2^7;
x0=-4;xn=4;
dx=(xn-x0)/M;
x=x0+(0:M)*dx;
y=x;
t0=0;tn=1;
dt=(tn-t0)/N;
t=t0+(0:N)*dt;
T=zeros(2,(M+1)^2);%将所有点排序
k=1;
for i=1:M+1
    for j=1:M+1
        T(1,k)=i;
        T(2,k)=j;
%         T(3,k)=k;
        k=k+1;
    end
end
c1=1*dt/(2*dx)*0.1;c2=1*dt/dx^2;b=1;
A=zeros((M+1)^2);
v=zeros((M+1)^2,1);
p=zeros(M+1);
p0=genU0(x0,xn,M);%初值
for i=1:M+1%初值变列向量
    P(b:b+M,1)=p0(i,:);
    b=b+M+1;
end
b=1;
for n=1:N
    for a=1:M+1%列向量变矩阵
        p(a,:)=P(b:b+M,n);
        b=b+M+1;
    end
    b=1;
%     p=p/sum(sum(p*dx^2));%密度函数规范化
%     Ex=sum(sin(x)./(1+x.^2).*sum(p,1)*dx^2);
%     Ey=sum((sin(y)./(1+y.^2))'.*sum(p,2)*dx^2);
    Exy=sum(sin(x)./(1+x.^2).*sum(p,1)*dx)*sum((sin(y)./(1+y.^2))'.*sum(p,2)*dx);
    for i=1:M+1
        for j=1:M+1
        %判断边界和内点
        if i==1||i==M+1||j==1||j==M+1
            n1=find(T(1,:)==i&T(2,:)==j);
            A(n1,n1)=1;
            v(n1,1)=0;%边值条件
        else%找相邻的9个点
            n1=find(T(1,:)==i&T(2,:)==j);%p(i,j)
            n2=find(T(1,:)==i+1&T(2,:)==j);%p(i+1,j)
            n3=find(T(1,:)==i-1&T(2,:)==j);%p(i-1,j)
            n4=find(T(1,:)==i&T(2,:)==j+1);%p(i,j+1)
            n5=find(T(1,:)==i&T(2,:)==j-1);%p(i,j-1)
            n6=find(T(1,:)==i+1&T(2,:)==j+1);%p(i+1,j+1)
            n7=find(T(1,:)==i+1&T(2,:)==j-1);%p(i+1,j-1)
            n8=find(T(1,:)==i-1&T(2,:)==j+1);%p(i-1,j+1)
            n9=find(T(1,:)==i-1&T(2,:)==j-1);%p(i-1,j-1)
            A(n1,n1)=1+c2;%赋值
            A(n1,n2)=-c2/4;
            A(n1,n3)=-c2/4;
            A(n1,n4)=-c2/4;
            A(n1,n5)=-c2/4;
            A(n1,n6)=-c2/10;
            A(n1,n7)=c2/10;
            A(n1,n8)=c2/10;
            A(n1,n9)=-c2/10;
%             v(n1,1)=P(n1,n)-c1*(sqrt(x(i+1)^2+y(j)^2+0.4)+Exy)*P(n2,n)...
%                 +c1*(sqrt(x(i-1)^2+y(j)^2+0.4)+Exy)*P(n3,n)...
%                 -c1*(sqrt(x(i)^2+y(j+1)^2+0.4)+Exy)*P(n4,n)...
%                 +c1*(sqrt(x(i)^2+y(j-1)^2+0.4)+Exy)*P(n5,n);
            v(n1,1)=P(n1,n)-c1*(1/2*x(i+1)+1/2*y(j)+sin(t(n))+Exy)*P(n2,n)...
                +c1*(1/2*x(i-1)+1/2*y(j)+sin(t(n))+Exy)*P(n3,n)...
                -c1*(1/3*x(i)-4/3*y(j+1)+cos(t(n))+Exy)*P(n4,n)...
                +c1*(1/3*x(i)-4/3*y(j-1)+cos(t(n))+Exy)*P(n5,n);
        end
        end
    end
    P(:,n+1)=A\v;
    if mod(n,2^6)==0
        n/N
    end
end


end