%% Main run file
clear all; clc;
warning off
addpath('azzalini', 'functions')

%% Get data and dimensions
[data, YMX] = xlsread('example_data.xlsx','model1');
names=YMX(4:end);
Y = data(:,2); % y variable
T = length(Y);
X = [ones(T,1) data(:,3:end)]; % X variable
K = size(X,2);
tau=0.10:.1:0.90; 

% split insample - outofsample

T_in=(T/3)*2; 
T_out=T_in+1:T;

% Quantile regression
q=length(tau);% quantiles
%% Do the quantile regressions
%beta=zeros(3,q,K-2);
Q_fit_in=zeros(T_in-1,q,K-2);
Q_fit_out=zeros(length(T_out),q,K-2);
for k=3:K
    X_in=[ones(T_in-1,1) Y(1:T_in-1) X(2:T_in,k)]; % intercept - lagged Y by 1 - one esogenous variable
    X_out=[ones(size(T_out,2),1) Y(T_in:T_out(end-1)) X(T_out,k) ];
    for r=1:q
        beta(:,r)=rq(X_in, Y(2:T_in), tau(r));
    end 
    % In-Sample fit of quantiles
    Q_fit_in_p=X_in*beta;
    Q_fit_in(:,:, k-2)=sort(Q_fit_in_p,2); % impose monotonocity
    % Out-of-sample fit of quantiles
    Q_fit_out_p=X_out*beta;
    Q_fit_out(:,:, k-2)=sort(Q_fit_out_p,2); % impose monotonocity
end

%% Quantile combination
Y_out=Y(T_out);
[w_QC, y_QC]=Q_comb(Q_fit_out, Y_out, tau);

% Graphs weight over time
xtime=data(T_out,1);
q_names={'10','20','30','40','50','60','70','80','90'};
qsel=[1 3 5 7 9];

for q=qsel
    ggfig=figure();
    plot(xtime,squeeze(w_QC(q,:,1:end)),'Linewidth',1.2 );
    title(['Quantile ', q_names{q}])
    legend('Q', names,'Location','northeast');
    ylim([0 1]);
    set(gca,'fontsize',13)
    grid on
end

% Fit skew-t distribution to the last forecast  

bins=min(Y):0.2:max(Y);
[lc_c, sc_c, sh_c, df_c] = QuantilesInterpolation(y_QC(end,:), tau);
ycdf_qcomb=(dskt(bins, lc_c, sc_c, sh_c, df_c))';

figure()
plot(bins, ycdf_qcomb)
title('Skew-t combined predictive distribution')