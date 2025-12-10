function p=disp_densty_function(P,M,N)
x0=-4;xn=4;
% x0=-1;xn=1;
b=1;
dx=(xn-x0)/M;
x=x0+(0:M)*dx;
y=x;
for n=1:N+1
    for a=1:M+1%列向量变矩阵
        p(a,:,n)=P(b:b+M,n);
        b=b+M+1;
    end
    b=1;
%     p(:,:,n)=p(:,:,n)/sum(sum(p(:,:,n)*dx^2));
end


figure
mesh(x,y,p(:,:,1))
xlabel('x_1')
ylabel('x_2')
zlabel('time 0')
figure
mesh(x,y,p(:,:,N/4))
xlabel('x_1')
ylabel('x_2')
zlabel('time 0.25')
figure
mesh(x,y,p(:,:,N/2))
xlabel('x_1')
ylabel('x_2')
zlabel('time 0.5')
figure
mesh(x,y,p(:,:,3*N/4))
xlabel('x_1')
ylabel('x_2')
zlabel('time 0.75')
figure
mesh(x,y,p(:,:,N+1))
xlabel('x_1')
ylabel('x_2')
zlabel('time 1')
end