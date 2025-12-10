function p=generate_numerical_solution2(N,M)
%半隐半显

t0=0;  tn=1;
%N= 2^14;
dt=(tn-t0)/N;
t=t0+(0:N)*dt;

x0= -6; xm= 6;%对称轴是1
% M= 2^10; 
dx=(xm-x0)/M;
x=x0+(0:M)*dx;

%分配内存
p=zeros(M+1,N+1);

c1=0.1;c2=0.1; 

%设置初值 服从N(1,1)
for j=1:M+1
    p(j,1)=1/(sqrt(2)*pi)*exp(-(x(j))^2/2);
end


for n=1:N
    %求解Ax=v;v=B*p_n
%     E=sum((sin(x)./(1+x.^2))'.*p(:,n)*dx);
     E=sum(x'.*p(:,n)*dx);
    for i=3:M
        a1(i,1)=-x(i-1)^2/2*c2*dt/dx^2;%p(i-1)_n+1
    end
    a1(1)=[];a1(2)=[];
    for i=2:M
        a2(i,1)=1+x(i)^2*c2*dt/dx^2;%p(i)_n+1
    end
    a2(1)=[];
    for i=2:M-1
        a3(i,1)=-x(i+1)^2/2*c2*dt/dx^2;%p(i+1)_n+1
    end
    a3(1)=[]; 
    %组装矩阵A
    A1=diag(a1,-1); A2=diag(a2,0); A3=diag(a3,1);
    A=A1+A2+A3;
    %生成矩阵B
    for i=3:M
        b1(i,1)=(sqrt(1+(x(i-1))^2)+sin(t(n))+E)*c1/2*dt/dx;%p(i-1)_n
    end
    b1(1)=[];b1(2)=[];
    for i=2:M
        b2(i,1)=1;%p(i)_n
    end
    b2(1)=[];
    for i=2:M-1
        b3(i,1)=-(sqrt(1+(x(i+1))^2)+sin(t(n))+E)*c1/2*dt/dx;%p(i+1)_n
    end
    b3(1)=[]; 
    %组装矩阵B
    B1=diag(b1,-1); B2=diag(b2,0); B3=diag(b3,1);
    B=B1+B2+B3;
    v=B*p(2:M,n);
    p(2:M,n+1)=A\v;
    
end


%边值
p(1,:)=0;
p(M+1,:)=0;

 p=p./(sum(p,1)*dx);%列和

p=p';
figure
mesh(x,t,p);
xlabel('x')
ylabel('t')
zlabel('p')
% title('banyinbanxian')
end