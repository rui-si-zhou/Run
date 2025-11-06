clear all
x=0;
y=0;
L=0.1;
%定义光源的属性
R=10;
r=1;

Distance=10*206264*149597870*1000; %units m;
D_star_planet=149597870*1000;
Rstar=6.963e8;%恒星的半径单位m
params.star=input('请选择恒星光谱：1.类太阳光谱。2.M矮星光谱。');
params.planet=1;
if params.star==1
    % 读取整个文件
data = readmatrix('D:\pythonProject\spectrum_sun.txt');
% 提取第一列
firstColumn = data(:, 1);
SecondColumn = data(:, 2);
a1=firstColumn; %类太阳恒星光谱的位置，流量
a2=SecondColumn;%类太阳恒星光谱的位置，波长
end

if params.star==2
% params.NB =262;%观测M矮星-地球系统的基线长度
data = readmatrix('D:\pythonProject\spectrum_proxima.txt');
% 提取第一列
firstColumn = data(:, 1);
SecondColumn = data(:, 2);
a1=firstColumn; %类太阳恒星光谱的位置，流量
a2=SecondColumn;%类太阳恒星光谱的位置，波长
% D_star_planet=D_star_planet*0.0403;
% Rstar=Rstar*0.15;
end
NK=4;
in=input('请选择系统参数设置：1.默认设置。2.自主设置');
if in==1
  qe=0.01;
  NB=11;
  s=1;
  rk=200;
  tt=20000;
  theta=0;
  kdet0=0.1:0.1:2;
else

qe=input('请输入望远镜通光效率（例如：0.01）:');
NB=input('请输入基线长度/m:');
s=input('请输入基线长度之比n(n:1):');%基线长度之比
rk=input('请输入望远镜半径/cm:');%定义望远镜半径,单位厘米四个望远镜口径一样，rk=A(面积单位cm2）*dt（s）*dlambda*通光效率
tt=input('请输入曝光时长/sec:');%sec
theta=input('请输入指向误差角度/rad:');
kdet0=input('请输入指向误差大小/mas:');
end


LB=s*NB;
x1=NB/2;y1=LB/2;
x2=-NB/2;y2=LB/2;
x3=-NB/2;y3=-LB/2;
x4=NB/2;y4=-LB/2;

maxlam=12*10.^-6;
minlam=7*10.^-6;
snr_cell=cell(1,3);
k_c=0;

ndlam=10;%宽波段取值
Nhalf=100;
Npsf=60;
per=2;%7等星7~12um流量大概为2 photon/s/m2/A

flux0=a1*NK*pi*rk.^2;
wave=a2;%A

h=6.626*10.^-34;%J.s
erg=1e-7;%erg与J的转化
c=3e8;%光速 m/s
flux=flux0*erg.*a2*1e-10/(h*c);
n_1 = find(abs(wave - minlam*1e10) < 1);
n_2 = find(abs(wave - maxlam*1e10) < 2);
h=6.626*10.^-34;%J.s
erg=1e-7;%erg与J的转化
c=3e8;%光速 m/s
det_lambda=1e-6;
dlam=(maxlam-minlam)*1e10;
%if wave>=7um & wave<=12um
Lambda_range=minlam:det_lambda:maxlam;

nlam=round((maxlam-minlam)/det_lambda)+1;
flux_dwave=round((n_2-n_1)/nlam);%0.5um的间距分隔波长；

sumflux=zeros(1,nlam);
for k=1:nlam
sumflux(k)=sum(flux(n_1+(k-1)*flux_dwave:n_1+(k)*flux_dwave),1)*dlam/(n_2-n_1);
end

plam=sumflux*tt*qe/1e2;
%plambda=plam(maxlam,minlam,NK,tt,rk,qe,per);%流量的计算问题；
%plambda=NK*50*tt*(rk.^2)*pi/4*5000*qe;
%plambda=2.5*2.5*1*NK*50*tt*(rk.^2)*pi/4*5000*qe; %photon/s/m2/nm


%导入行星流量 10pc处的地球样本
M=csvread('D:\pythonProject\Earth_288K_modtran_1002.csv',0,0);
Flux_planet=M(:,10);%(12um_32:70;11um:70:116;10um:116:171;9um:171:241;8um:241:330)unit:erg/(s.cm.^-2.um）
k=[1 32 70 116 171 241 330];
I0_planet=zeros(1,nlam);
for k_fplanet=1:nlam
    n_lambda=Lambda_range(k_fplanet);
    n_Flux=Flux_planet(k(k_fplanet):k(k_fplanet+1));
    I0_planet(k_fplanet)=(sum(n_Flux)/length(n_Flux))*4*pi*rk.^2*tt*qe*(n_lambda)/1e2/(6.626e-27*3e8);%unit:photons
end


ksize=0;
Lambda_range=7:12;







x_plot=-1:0.05:1;
y_plot=-1:0.05:1;
nx=length(x_plot);
nn=nx.^2;
Vp1=zeros(1,nn);Vp2=zeros(1,nn);Vp3=zeros(1,nn);Vp4=zeros(1,nn);
Isave = zeros(1,nn );
Isave1=zeros(1,nn );
Isave2=zeros(1,nn );
Vsave=zeros(1, nn);
Istar=zeros(1,nn);

snrk=zeros(1,nn);
alphasn=zeros(1,100);
betasn=zeros(1,100);
%alpha1和beta1表示行星距离恒星的角距单位为角秒，alpha、beta是行星初始位置
kk=0;


Date = cell(1,4);
Isave0=zeros(1,nn);
Nh=10;
U=1/4*transpose([0,0,sqrt(2),sqrt(2);sqrt(2),sqrt(2),0,0; 1 -1 1i -1i;1i -1i 1 -1]);
pixel_planet=D_star_planet/Distance;





 dxk=0;dyk=0;n_e=0;%kdet0
 kdet=0;
 kn=length(kdet0);
 zsn1=zeros(1,kn);
    
po=0;
ksnr=0;  
pixelscal=Rstar/(Distance*Nh);
       

for kab=kdet0
    po=po+1;
ksnr=ksnr+1;
a0=kab*4.848e-9/pixelscal/1e5*cos(theta);
b0=kab*4.848e-9/pixelscal/1e5*sin(theta);
    
detopd=kdet/5000;
dk=detopd*NB*1/2;
% dk=kdet/5000;
% dd=-dk+(dk+dk)*rand(8,1);
dk1=dk;dk2=dk;dk3=dk;dk4=dk;

    

%改成圆形
% for detlambda=1:ndlam

%     lambda=7*10.^-6+0.5*10.^-6*detlambda;
klam=1/9.5e-6;%宽波段波长的叠加sum（1/lambda）
ws1=0;ws2=0;ws3=0;ws4=0;
%     kkk=detlambda;
    Is=1;
% alphas=-5;
% betas=-5;
% Vs1=I1./I2.*(rk.*cos(2.*pi.*(alphas.*x1+betas.*y1)/lambda)+1i.*rk.*sin(2.*pi.*(alphas.*x1+betas.*y1)/lambda));%x,y不应该这么加baseline，lambada和;望远镜本身有指向
% Vs2=I1./I2.*(rk.*cos(2.*pi.*(alphas.*x2+betas.*y2)/lambda)+1i.*rk.*sin(2.*pi.*(alphas.*x2+betas.*y2)/lambda));
% Vs3=I1./I2.*(rk.*cos(2.*pi.*(alphas.*x3+betas.*y3)/lambda)+1i.*rk.*sin(2.*pi.*(alphas.*x3+betas.*y3)/lambda));
% Vs4=I1./I2.*(rk.*cos(2.*pi.*(alphas.*x4+betas.*y4)/lambda)+1i.*rk.*sin(2.*pi.*(alphas.*x4+betas.*y4)/lambda)); 

Istarr1=zeros(1, nn);
Istarr2=zeros(1, nn);
Istarr3=zeros(1,nn);
Istarr4=zeros(1,nn);
Iplanet=zeros(1,nn);
Iplanetr=zeros(1,nn);

Istar1=zeros(1, nn);
Istar2=zeros(1, nn);
Istar3=zeros(1,nn);
Istar4=zeros(1,nn);
Istar3_4=zeros(1,nn);
snoise=zeros(1,nn);
for nlambda=Lambda_range
    
    Vs1=0;Vs2=0;Vs3=0;Vs4=0;Vs10=0;
    plambda=plam(nlambda-6);
    I_planet=I0_planet(nlambda-6);
    
   lambda=nlambda*10.^-6;
   klam=1/lambda;
   dNh=0.02;
   Nh=10;
for alphastar=-Nh:dNh:Nh
    for betastar=-Nh:dNh:Nh 
  alpha=pixelscal*(alphastar+a0);
  beta=pixelscal*(betastar+b0);
  Is1=1/(2*Nh/dNh+1);
%   dk1=random('Poisson',dk*1e5)/1e5;
%   dk2=random('Poisson',dk*1e5)/1e5;
%   dk3=random('Poisson',dk*1e5)/1e5;
%   dk4=random('Poisson',dk*1e5)/1e5;
%   if dk1-dk>1e-2
%      dk1=0;
%   end
%    if dk2-dk>1e-2
%      dk2=0;
%    end
%    if dk3-dk>1e-2
%      dk3=0;
%    end
%    if dk4-dk>1e-2
%      dk4=0;
%   end
 dx1=dk1*dxk;dy1=dk1*dyk;
 dx2=0;dy2=0;
 dx3=dk1*dxk;dy3=dk1*dyk;
 dx4=0;dy4=0;

  phis1=(2.*pi.*(alpha.*(x1+dx1)+beta.*(y1+dy1))*klam);
  phis2=(2.*pi.*(alpha.*(x2+dx2)+beta.*(y2+dy2))*klam);
  phis3=(2.*pi.*(alpha.*(x3+dx3)+beta.*(y3+dy3))*klam);
  phis4=(2.*pi.*(alpha.*(x4+dx4)+beta.*(y4+dy4))*klam);

  Vs1=Is1.*(cos(phis1)+1i.*sin(phis1))+Vs1;
  Vs2=Is1.*(cos(phis2)+1i.*sin(phis2))+Vs2;
  Vs3=Is1.*(cos(phis3)+1i.*sin(phis3))+Vs3;
  Vs4=Is1.*(cos(phis4)+1i.*sin(phis4))+Vs4;
    end
end


U=1/4*transpose([0,0,sqrt(2),sqrt(2);sqrt(2),sqrt(2),0,0; 1 -1 1i -1i;1i -1i 1 -1]);
[Vp,Wp,Is1,Is2,Is3,Is4]=combiner(Vs1,Vs2,Vs3,Vs4,U);
% n=Nhalf;
% RR=n-1;
% nn=(n*2+1).^2;
% Isaver = zeros(1,nn );
% Isaver1=zeros(1,nn );
% Isaver2=zeros(1,nn );
% Vsaver=zeros(1, nn);
% Istarr1=zeros(1, nn);
% Istarr2=zeros(1, nn);
% Istarr3=zeros(1,nn);
% Istarr4=zeros(1,nn);
% Iplanetr=zeros(1,nn);
% alphasn1=zeros(1,100);
% alphasn2=zeros(1,100);
% betasn1=zeros(1,100);
% betasn2=zeros(1,100);
% snrkr=zeros(1,nn);
number=0;
for alpha1=x_plot
   for beta1=y_plot
        number=1+number;
        phi1=(2.*pi.*(pixel_planet*alpha1.*(x1+dx1)+pixel_planet*beta1.*(y1+dy1))*klam);
        phi2=(2.*pi.*(pixel_planet*alpha1.*(x2+dx2)+pixel_planet*beta1.*(y2+dy2))*klam);
        phi3=(2.*pi.*(pixel_planet*alpha1.*(x3+dx3)+pixel_planet*beta1.*(y3+dy3))*klam);
        phi4=(2.*pi.*(pixel_planet*alpha1.*(x4+dx4)+pixel_planet*beta1.*(y4+dy4))*klam);
        %if beta1<round(sqrt((RR+1).^2-(alpha1).^2))&&beta1>round(sqrt((RR-1).^2-(alpha1).^2)) || -1*beta1<round(sqrt((RR+1).^2-(alpha1).^2))&&-1*beta1>round(sqrt((RR-1).^2-(alpha1).^2))  
     
        Vp1(1,number)=(cos(phi1)+1i.*sin(phi1));
        Vp2(1,number)=(cos(phi2)+1i.*sin(phi2));
        Vp3(1,number)=(cos(phi3)+1i.*sin(phi3));
        Vp4(1,number)=(cos(phi4)+1i.*sin(phi4));  
    
%         V1=V10*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         V2=V20*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         V3=V30*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         V4=V40*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
  
       
       [Vp,Wp,Ip1,Ip2,Ip3,Ip4]=combiner(Vp1(1,number),Vp2(1,number),Vp3(1,number),Vp4(1,number),U);%U不应该放在循环里面，应该是确定的值 设置最低阈值优化U10.^-3
              
        Iplanet(1,number)=(Ip3-Ip4)*I_planet+Iplanet(1,number);%+Iplanet(1,number);        
        Istar1(1,number)=Is1*plambda+Istar1(1,number);
        Istar2(1,number)=Is2*plambda+Istar2(1,number);
        Istar3(1,number)=Is3*plambda+Istar3(1,number);
        Istar4(1,number)=Is4*plambda+Istar4(1,number);%+Istar(1,number);
%         Istar3_4(1,number)=I3_4*plambda+Istar3_4(1,number);
%         Istar=Istar3_4(1,number);
        snoise(1,number)=(abs(Istar3(1,number)+Istar4(1,number))+abs(Iplanet(1,number))+abs(Istar3(1,number)-Istar4(1,number)).^2+10*10*n_e*tt);
        snrk(1,number)=abs(Iplanet(1,number))/sqrt(snoise(1,number));

%         else
%             Isave(1,number)=0+Isave(1,number);
%             Iplanet(1,number)=0+Iplanet(1,number);
%             snrk(1,number)=0;
%         end
        
%          snrk(1,number)=snr(abs(Iplanet(1,number)),abs((Isave(1,number))));
        if snrk(1,number)>=10
            kk=kk+1;
            alphasn(1,kk)=alpha1;
            betasn(1,kk)=beta1;
        end
%         if snrk(1,number)>=180
%             kk=kk+1;
%             alphasn1(1,kk)=alpha1;
%             betasn1(1,kk)=beta1;            
%         end        
    end
end
end

% plot(thetao1,zsnro1,'*')
zsnk=max(max(snrk));
zsn1(1,ksnr)=zsnk;
Date{po}=zsn1;
end


zsnr=reshape(snrk,nx,nx);

max_snr=max(max(zsnr));
fprintf('最大信噪比:%d\n',max_snr);
efficiency=kk/number;
fprintf('观测效率:%d\n',efficiency);


if params.star==1&&params.planet==1
folderPath = 'D:\date\Output_syserr_SE';  % 替换为你想创建文件夹的路径
savePath1 = 'D:\date\Output_syserr_SE\point_erro.eps';
savePath='D:\date\Output_syserr_SE\point_erro.mat';
end
if params.star==1&&params.planet==2
folderPath = 'D:\date\Output_syserr_SJ';  % 替换为你想创建文件夹的路径
savePath1 = 'D:\date\Output_syserr_SJ\point_erro.eps';
savePath='D:\date\Output_syserr_SJ\point_erro.mat';
end
if params.star==2&&params.planet==2
folderPath = 'D:\date\Output_syserr_MJ';  % 替换为你想创建文件夹的路径
savePath1 = 'D:\date\Output_syserr_MJ\point_erro.eps';
savePath='D:\date\Output_syserr_MJ\point_erro.mat';
end
if params.star==2&&params.planet==1
folderPath = 'D:\date\Output_syserr_ME';  % 替换为你想创建文件夹的路径
savePath1 = 'D:\date\Output_syserr_ME\point_erro.eps';
savePath='D:\date\Output_syserr_ME\point_erro.mat';
end
save(savePath,'max_snr','efficiency','zsn1','kdet0','qe','NB','s','rk','rk','tt','kdet0','theta');
fprintf('数据保存路径为: %s\n', savePath);

figure(1)
plot(kdet0,zsn1,'-*')
title('The influence of pointing error on signal-to-noise ratio')
xlabel('pointing error(mas)')
ylabel('SNR')
set(gca,'linewidth',1,'fontsize',10,'fontname','Times'); %set axis
set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
set(gca,'box','on');
saveas(gcf, savePath1);
if in==1
fprintf('图片保存路径为: %s\n', savePath1);
end