function Y=rsn(n,location,scale,shape)
Y=zeros(n,1);
    delta=shape/sqrt(1+(shape*shape));
    for i=1:n
        T0=randn(1);
        T1=randn(1);
        Y(i)=location+scale*(delta*abs(T0)+sqrt((1-delta)^2)*T1);
    end
end
