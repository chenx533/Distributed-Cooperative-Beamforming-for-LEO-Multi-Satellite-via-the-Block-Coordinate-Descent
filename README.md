## Distributed Cooperative Beamforming for Spectrum Sharing in GEO-LEO Heterogeneous Multi-Satellite System
## 1. 代码结构目录
本文档是 “Distributed Cooperative Beamforming for Spectrum Sharing in GEO-LEO Heterogeneous Multi-Satellite System” 的配套代码运行和编程思路说明，代码结构目录如下：
```matlab

├─Algorithms        % 主要的波束成形算法
│  ├─GEO Beamforming    % GEO的波束成形算法
│  │      MGMBF.m       % CCCP对比算法
│  │      NEPvLSE.m     % 所提算法
│  │      SDRHeuristic.m    % SDR启发式对比算法
│  │
│  └─LEO Beamforming    % LEO的波束成形算法
│          DiFP_ADMM.m  % 分布式，有干扰规避
│          DiFP_NoSIA.m % 分布式，无干扰规避
│          CFP_ADMM.m   % 集中式，有干扰规避
│          CFP_NoSIA.m  % 集中式，无干扰规避
│          NCFP_ADMM.m  % 非协作，有干扰规避
│          NCFP_NoSIA.m % 非协作，无干扰规避
├─Auxfunc           % 辅助函数
│      getGeoRate.m     % 计算GEO系统速率
│      getLeoRate.m     % 计算LEO系统速率
├─Channel           % 信道生成脚本以及信道数据
├─Results           % 绘图结果
│   ├─figure1
│   ├─figure2
│   ├─figure3
│   ├─figure6
│   ├─figure7
│   └─figure8
│  main.m           % 主文件
│  figure1.m        % figure1仿真绘图，对应论文Fig. 5
│  figure2.m        % figure2仿真绘图，对应论文Fig. 6所有打标记的线（即除了No LEO Interference以外的线）
│  figure2_NoLEOInterference.m  % figure2补充绘图，对应手稿Fig. 6的虚线（即No LEO Interference）
│  figure3.m        % figure3仿真绘图，对应论文Fig. 7
│  figure4_5.m      % figure4和figure5仿真绘图，对应论文Fig. 8和Fig. 9（不直接出图，根据lse和gse两个结果plot）
└─ README.md        % 说明文档
```
在首次运行的时候，先切换到```Channel```文件夹下，运行```script.m```脚本生成蒙特卡洛仿真信道数据，保存在带时间戳的文件夹中，注意运行过程中不要切换目录。后续运行可直接加载信道数据运行，从而提升仿真速度。除非场景有变化，否则不需要每次都生成数据。

波束成形算法可先通过```main.m```文件测试运行效果，测试无误后，运行各仿真绘图脚本（```figurexx.m```），得到不同图片的数据和图窗。其中```figure4_5.m```不会直接弹出图窗，只会在工作区显示仿真数据，需自己再绘图。

## 2. 生成信道
信道仿真的相关程序位于文件夹```Channel```目录下，```Channel```的目录结构如下：
```matlab
├─Channel_Data          % 信道数据文件
│      channMatrix_Monte_1.mat
│      ...
│      channMatrix_Monte_1000.mat
├─coordinate convert    % 坐标转换辅助函数
│      glb2loc.m
│      loc2glb.m
│      satudist.m
├─table                 % 3GPP信道配置参数表格
│      DenseUrban_LOS_Ka.mat
│      ...
│      Urban_NLOS_S.mat
│      t672_1aa.mat
│      t672_1ab.mat
├─TLE files             % 卫星星座TLE文件
│       geoSatellite.tle
│       leoSatellites.tle
│       GEO_LEO_multisatellites.tle
│       ...
│    
│  GEO-LEO-Scene.mlx            % GEO-LEO场景可视化
│  getHetSysCSI.m               % 生成异构系统的所有信道
│  generateMultiBeamChannel.m   % 生成GEO的多波束信道
│  generateNTNChannel.m         % 生成LEO的NTN信道
│  getGTPos.m                   % 获取GEO用户位置
│  getLUPos.m                   % 获取LEO用户位置
│  getOffAxisAngle.m            % 获取波束中心夹角
│  PerfectChannelEstimate.m     % 提取生成的NTN信道系数并重排
│  SoundChanStateInfo.m         % CSI探测（加了模拟波束的信道）   
│  script.m                     % 基础脚本，运行即可得到Channel_Data中的信道数据
```
考虑 GEO-LEO 协同波束成形算法，编程的难点包括：场景布局、信道生成、高轨波束成形、低轨卫星用户调度、低轨卫星波束成形的表示。下面逐一进行说明。
### 2.1. 场景布局
场景中需要一颗 GEO 卫星和$4\sim5$颗 LEO 卫星、按簇分布的 GEO 终端多播组以及普通的单天线 LEO 用户。基于 Matlab 自带的卫星通信工具箱[^1]，对于 GEO/LEO 卫星，采用```satellite```函数添加 GEO 和 LEO 卫星对象。代码如下： 
[^1]:Satellite Communications Toolbox
```matlab
% 添加 GEO 卫星
prm.geoSat = satellite(prm.scenario,'geoSatellite.tle');
% 添加 LEO 卫星
prm.leoSat = satellite(prm.scenario,'leoSatellites.tle');
% 查看GEO-LEO共存卫星场景
satelliteScenarioViewer(prm.scenario,'Dimension','3D','ShowDetails',false);
```

为了设置用户位置，我们先用```states```函数查看 GEO 卫星的星下点位置，进而推断出卫星的大致覆盖范围。当用户添加完成后，可结合```fieldOfView```查看用户是否在覆盖区域内。

假设 GEO 用户群均匀地分布在波束中心，如[下图](#geocell)所示，假设覆盖范围（圆形）的半径为 $R$，六边形的边长为 $l$，则 $R=\sqrt{7}l$。由此可以确定7个小区的波束中心点为：$(0,0)$，$(0,\sqrt{3}l)$，$(1.5l,\frac{\sqrt{3}}{2}l)$，$(1.5l,-\frac{\sqrt{3}}{2}l)$，$(0,-\sqrt{3}l)$，$(-1.5l,-\frac{\sqrt{3}}{2}l)$，$(-1.5l,\frac{\sqrt{3}}{2}l)$。

<a id="geocell"></a>
<center>
<img src="Images/geoBeamPos.png" width=500>
<br>
<font color=gray>图1 GEO小区用户组中心分布示意图</font>
<br>
</center>

若星下点为$(x,y)$，则所有波束中心加上偏移量 $(x,y)$。Matlab 仿真代码如下：
```matlab
clear;clc;

R=2*sqrt(7);
l=R/sqrt(7);
pgon1 = nsidedpoly(6,'Center',[0,0],'SideLength',l);
pgon2 = nsidedpoly(6,"Center",[0,sqrt(3)*l],"SideLength",l);
pgon3 = nsidedpoly(6,"Center",[1.5*l,sqrt(3)*l/2],"SideLength",l);
pgon4 = nsidedpoly(6,"Center",[1.5*l,-sqrt(3)*l/2],"SideLength",l);
pgon5 = nsidedpoly(6,"Center",[0,-sqrt(3)*l],"SideLength",l);
pgon6 = nsidedpoly(6,"Center",[-1.5*l,-sqrt(3)*l/2],"SideLength",l);
pgon7 = nsidedpoly(6,"Center",[-1.5*l,sqrt(3)*l/2],"SideLength",l);

figure(1)
plot([pgon1 pgon2 pgon3 pgon4 pgon5 pgon6 pgon7]);
hold on
viscircles([0,0],R);
x=[0;0;1.5*l;1.5*l;0;-1.5*l;-1.5*l];
y=[0;sqrt(3)*l;sqrt(3)*l/2;-sqrt(3)*l/2;-sqrt(3)*l;-sqrt(3)*l/2;sqrt(3)*l/2];
scatter(x,y,"Marker",".");
axis equal
```
回到代码中的情况，GEO 卫星星下点的位置为 $(6.3473^{\circ}\;\text{N},75.8812^{\circ}\;\text{E})$，经过地图选点，最北边的纬度大致为 $34.7815^{\circ}\;\text{N}$，因此半径设置为 $R=34.7815-6.3473=28.4342$，根据上述波束小区中心计算代码，可以确定 $7$ 个波束中心的经纬度。采用```groundStation```函数添加 GEO 终端对象，代码如下：
```matlab
[lat,lon] = getGeoSitePosition(prm.geoSatPos,28.4342,prm.nUserPerGeoBeam);
prm.geoTerminal = groundStation(prm.scenario,lat,lon);

function [lat,lon] = getGeoSitePosition(geoSatPos,R,nUserPerGeoBeam)
    % geoSatPos: Nadir of GEO satellite
    % R: Coverage radius
    % nUserPerGeoBeam: number of users per GEO beam
    l = R/sqrt(7);
    center_lat = geoSatPos(1)+[0;sqrt(3)*l;sqrt(3)*l/2;-sqrt(3)*l/2;-sqrt(3)*l;-sqrt(3)*l/2;sqrt(3)*l/2];
    center_lon = geoSatPos(2)+[0;0;1.5*l;1.5*l;0;-1.5*l;-1.5*l];
    lat = repelem(center_lat,nUserPerGeoBeam) -2.5 + 5*rand(7*5,1);
    lon = repelem(center_lon,nUserPerGeoBeam) -2.5 + 5*rand(7*5,1);
end

```
对于 LEO 用户，考虑协作的情况，用户均匀分布在一个比 GEO 覆盖范围略小的圆形覆盖区域内，按照圆形中均匀分布的情况随机生成 LEO 用户位置，并同样采用 ```groundStation``` 函数添加 LEO 用户对象，代码如下：
```matlab
[lat,lon] = getLeoUserPosition(prm.geoSatPos,20,prm.nLeoUser);
prm.leoUser = groundStation(prm.scenario,lat,lon);

function [lat,lon] = getLeoUserPosition(geoSatPos,R,nLeoUser)
    % geoSatPos: Nadir of GEO satellite
    % R: Coverage radius
    % nLeoUser: number of LEO users
    theta = sort(2*pi*rand(1,nLeoUser)); % uniformly distributed angle
    r = R .* sqrt(rand(1,nLeoUser));     % uniformly distributed radius
    
    % convert to x-y coordinate
    lat = geoSatPos(1) + r .* sin(theta);
    lon = geoSatPos(2) + r .* cos(theta);
end

```
最终生成的 GEO 终端和 LEO 用户分布如[下图](#fig:scene)所示，红色为按簇分布的 GEO 终端，蓝色为均匀分布的 LEO 用户。
<a id="fig:scene"></a>
<center>
<img src="Images/scene.png" width=500>
<br>
<font color=gray>图2 GEO 终端和 LEO 用户在卫星场景中的分布</font>
<br>
</center>


### 2.2. 信道生成
生成信道首先需要获取AoD、AoA、ZoD、ZoA四个角度。不同于以往的同类型卫星场景，生成的信道需要用四个矩阵记录，分别是：GEO-GEO信道、GEO-LEO干扰信道、LEO-LEO信道、LEO-GEO干扰信道。
#### 2.2.1. 角度与坐标理论分析
##### 2.2.1.1. 星地角度转换关系
在获取角度之前，我们先进行星地俯仰角度转换关系分析。如[下图](#fig:aer)所示，通过几何辅助线，不难发现，地面仰角$\alpha$和角度$\beta$是互余的，同时$\angle 1$和$\beta$也是互余的，因此可以确定$\angle 1=\alpha$。对于由辅助线构成的直角三角形，最长边的长度为$h_0+R_E$，最短边的长度为$R_E\cos\alpha$，结合角度$\theta$的正弦关系，有
$$\begin{equation}
	\sin\theta=\frac{R_E\cos\alpha}{R_E+h_0}
\end{equation}$$
此即为$\theta$和$\alpha$的转换关系。进一步地，若要求出星地距离$d$，根据辅助线构成的大直角三角形，应用勾股定理，有以下关系
$$\begin{equation}
	\sqrt{(R_E+h_0)^2-(R_E\cos\alpha)^2}=d+R_E\sin\alpha
\end{equation}$$
将根号内部去掉括号并整理，即可得到3GPP TR38.811的式(6.6-3)
$$\begin{equation}
	d=\sqrt{R_E^2\sin^2\alpha+h_0^2+2h_0R_E}-R_E\sin\alpha
\end{equation}$$

<a id="fig:aer"></a>
<center>
<img src="Images/aer.png" width=200>
<br>
<font color=gray>图3 星地俯仰角关系</font>
<br><br>
</center>

获取卫星相对于地面GT（GEO用户）或UT（LEO用户）的方位角和俯仰角信息，经过验证，该变量可以通过函数```aer```获得。进一步地，将```aer```函数的输入参数```asset```和```target```置换，可以获得地面GT（GEO用户）或UT（LEO用户）相对于卫星的方位角和俯仰角信息。

##### 2.2.1.2. 波束夹角分析
GEO波束夹角分析涉及到空间球坐标系向量的夹角。根据本科教材《高等数学 上册》P237页，对于空间直角坐标系，两个向量$\mathbf{n}_1=(x_1,y_1,z_1)$和$\mathbf{n}_2=(x_2,y_2,z_2)$之间的夹角计算公式为
$$\begin{equation}
	\cos\alpha=\cos\alpha=\frac{\mathbf{n}_1\cdot\mathbf{n}_2}{|\mathbf{n}_1|\cdot|\mathbf{n}_2|}
\end{equation}$$
也即
$$\begin{equation}
	\cos\alpha=\frac{x_1x_2+y_1y_2+z_1z_2}{\sqrt{x_1^2+y_1^2+z_1^2}\sqrt{x_2^2+y_2^2+z_2^2}}
\end{equation}$$
接着，根据直角坐标系与球坐标系的转换公式（《高等数学 下册》P32）
$$\begin{equation}
\begin{cases}
		x=\rho\sin\varphi\cos\theta, & 0\leqslant\rho<+\infty, \\
		y=\rho\sin\varphi\sin\theta, & 0\leqslant\varphi\leqslant\pi, \\
		z=\rho\cos\varphi, & 0\leqslant\theta<2\pi. 
\end{cases}
\end{equation}$$
假设两个空间球坐标的$\rho$均为 1，即$\mathbf{n}_1=(1,\varphi_1,\theta_1)$和$\mathbf{n}_2=(1,\varphi_2,\theta_2)$，则分母处向量的长度均为 1，夹角为
$$\begin{equation}
\begin{aligned}
	\cos\alpha=&\sin\varphi_1\cos\theta_1\sin\varphi_2\cos\theta_2+\sin\varphi_1\sin\theta_1\sin\varphi_2\sin\theta_2+\cos\varphi_1\cos\varphi_2\\
	=&\sin\varphi_1\sin\varphi_2(\cos\theta_1\cos\theta_2+\sin\theta_1\sin\theta_2)+\cos\varphi_1\cos\varphi_2\\
	=&\sin\varphi_1\sin\varphi_2\cos(\theta_1-\theta_2)+\cos\varphi_1\cos\varphi_2
\end{aligned}
\end{equation}$$

因此，对于[下图](#fig:getoffaxisangle)球坐标中的任意两个向量，有夹角
$$\begin{equation}
	\alpha=\cos^{-1}\left(\sin\varphi_1\sin\varphi_2\cos(\theta_1-\theta_2)+\cos\varphi_1\cos\varphi_2\right)
\end{equation}$$

<a id="fig:getoffaxisangle"></a>
<center>
<img src="Images/getOffAxisAngle.png" width=400>
<br>
<font color=gray>图4 球坐标系夹角计算</font>
<br><br>
</center>

#### 2.2.2. 获取链路的四个角度
GEO-GT链路用一个结构体数组 ```gg_link``` 储存，该结构体数组的维度为“用户组数×每组用户数”，每个结构体包含四个域，分别是 ```AoA```、```EoA```、```AoD```、```EoD```。例如，当我们索引 ```gg_link(1,2).AoA``` 时，表示的是第 1 个用户组中第 2 个用户的到达方位角。

首先对 ```gg_link``` 进行初始化
```matlab
gg_link = repmat(struct('AoA',0,'EoA',0,'AoD',0,'EoD',0),prm.nGeoGroup,prm.nUserPerGeoBeam);
```
其中 ```struct('AoA',0,'EoA',0,'AoD',0,'EoD',0)``` 表示创建一个包含 ```AoA```、```EoA```、```AoD```、```EoD``` 四个域的结构体，```repmat``` 函数对该结构体进行复制，扩展为相应维度的结构体数组。

其次，用 ```aer``` 函数分别获取到达方向的两个角度（AoA、EoA），以及离开方向的两个角度（AoD、EoD），借助 ```table``` 数据类型完成结构体数组的赋值。代码如下：
```matlab
[AoA,EoA] = aer(prm.geoTerminal,prm.geoSat,prm.observeTime);
[AoD,EoD] = aer(prm.geoSat,prm.geoTerminal,prm.observeTime);
gg_link = reshape(table2struct(table(AoA,EoA,AoD,EoD)),[prm.nUserPerGeoBeam,prm.nGeoGroup]).';
```

GEO-LU链路用一个结构体数组 ```gl_link``` 储存，该结构体数组的维度为“用户数×1”，每个结构体包含四个域，分别是 ```AoA```、```EoA```、```AoD```、```EoD```。例如，当我们索引 ```gl_link(1).AoA``` 时，表示的是GEO卫星到第 1 个用户的到达方位角。

首先对 ```gl_link``` 进行初始化
```matlab
gl_link = repmat(struct('AoA',0,'EoA',0,'AoD',0,'EoD',0),prm.nLeoUser,1);
```

其次，用 ```aer``` 函数分别获取到达方向的两个角度（AoA、EoA），以及离开方向的两个角度（AoD、EoD），借助 ```table``` 数据类型完成结构体数组的赋值。代码如下：
```matlab
[AoA,EoA] = aer(prm.leoUser,prm.geoSat,prm.observeTime);
[AoD,EoD] = aer(prm.geoSat,prm.leoUser,prm.observeTime);
gl_link = table2struct(table(AoA,EoA,AoD,EoD));
```

LEO-LU链路用结构体数组 ```ll_link``` 储存，该结构体数组的维度为“卫星数×用户数”。初始化代码如下：
```matlab
ll_link = repmat(struct('AoA',0,'EoA',0,'AoD',0,'EoD',0),prm.nLEOSat,prm.nLeoUser);
```

由于 ```aer``` 函数无法同时获取多卫星和多用户之间的所有链路，采用 ```for``` 循环，对每个用户分别获取其到所有卫星的链路，代码如下：
```matlab
for u = 1:prm.nLeoUser
    [AoA,EoA] = aer(prm.leoUser(u),prm.leoSat,prm.observeTime);
    [AoD,EoD] = aer(prm.leoSat,prm.leoUser(u),prm.observeTime);
    ll_link(:,u) = table2struct(table(AoA,EoA,AoD,EoD));
end
```

LEO-GT链路用结构体数组 ```lg_link``` 储存，该结构体数组的维度为“卫星数×用户数”。注意到为了减少表示的维度，此处不再区分GEO终端的分组，统一基于GEO终端数进行表示。初始化和计算的代码如下：
```matlab
lg_link = repmat(struct('AoA',0,'EoA',0,'AoD',0,'EoD',0),prm.nLEOSat,prm.nGeoGroup*prm.nUserPerGeoBeam);
```
```matlab
for i = 1:prm.nGeoGroup*prm.nUserPerGeoBeam
    [AoA,EoA] = aer(prm.geoTerminal(i),prm.leoSat,prm.observeTime);
    [AoD,EoD] = aer(prm.leoSat,prm.geoTerminal(i),prm.observeTime);
    lg_link(:,i) = table2struct(table(AoA,EoA,AoD,EoD));
end
```
#### 2.2.3. CSI矩阵获取
CSI矩阵总体可以分为两种类型：一种是以GEO卫星主导的多波束信道，包含 GEO-GT 链路及 GEO-LU 链路；一种是以LEO卫星主导的NTN CDL相控阵天线信道，包含 LEO-LU 链路以及 LEO-GT 链路。
<br>

## 3. QCQP问题求解
多约束QCQP问题可以通过共识ADMM算法进行求解，下面介绍该算法的详细推导过程，并进行仿真。
### 3.1. QCQP问题形式
QCQP有凸和非凸两种。根据Stephen Boyd的《Convex Optimization》中介绍，凸QCQP问题具有如下形式：

$$\begin{equation}
\begin{aligned}
	\min_{\mathbf{x}\in\mathcal{C}^{n}}\quad&\mathbf{x}^{H}\mathbf{A}_{0}\mathbf{x}-2\mathfrak{R}\left\{\mathbf{b}_{0}^{H}\mathbf{x}\right\}\\
	\text{s.t.}\quad&\mathbf{x}^{H}\mathbf{A}_{i}\mathbf{x}-2\mathfrak{R}\left\{\mathbf{b}_{i}^{H}\mathbf{x}\right\}\leq c_{i},\;\forall i=1,\ldots,m.
\end{aligned}
\end{equation}$$

其中$\mathbf{A}_{i}\in\mathcal{S}_{+}^{n},i=0,1,\ldots,m$。这一问题称为二次约束二次规划（QCQP）。在QCQP中，当时，我们在椭圆的交集构成的可行集上极小化凸二次函数。

### 3.2. ADMM算法求解框架
引入共识ADMM进行常规QCQP问题的求解。首先将\eqref{eq:qcqp}中的问题转换为以下的共识形式：
$$\begin{equation}
	\begin{aligned}
		\min_{\mathbf{x},\left\{\mathbf{z}_{i}\right\}_{i=1}^{m}}\quad&\mathbf{x}^{H}\mathbf{A}_{0}\mathbf{x}-2\mathfrak{R}\left\{\mathbf{b}_{0}^{H}\mathbf{x}\right\}\\
		\text{s.t.}\quad&\mathbf{z}_{i}^{H}\mathbf{A}_{i}\mathbf{z}_{i}-2\mathfrak{R}\left\{\mathbf{b}_{i}^{H}\mathbf{z}_{i}\right\}\leq c_{i},\\
		&\mathbf{z}_{i}=\mathbf{x},\;\forall i=1,\ldots,m.
	\end{aligned}
\end{equation}$$

令$\mathbf{z}\triangleq\left\{\mathbf{z}_{i}\right\}_{i=1}^{m}$，写出其增广拉格朗日函数，有
$$\begin{equation}
	L_{\rho}\left(\mathbf{x},\mathbf{z},\mathbf{y}\right)=\mathbf{x}^{H}\mathbf{A}_{0}\mathbf{x}-2\mathfrak{R}\left\{\mathbf{b}_{0}^{H}\mathbf{x}\right\}+\sum_{i=1}^{m}\mathbf{y}_{i}^{H}\left(\mathbf{z}_{i}-\mathbf{x}\right)+\frac{\rho}{2}\sum_{i=1}^{m}\left\|\mathbf{z}_{i}-\mathbf{x}\right\|^2
\end{equation}$$

或者对于后面两项，定义$\mathbf{y}=\frac{1}{\rho}\mathbf{u}$，将\eqref{eq:arguLagrange}等效为如下形式：
$$\begin{equation}
	L_{\rho}\left(\mathbf{x},\mathbf{z},\mathbf{u}\right)=\mathbf{x}^{H}\mathbf{A}_{0}\mathbf{x}-2\mathfrak{R}\left\{\mathbf{b}_{0}^{H}\mathbf{x}\right\}+\frac{\rho}{2}\left(2\sum_{i=1}^{m}\mathbf{u}_{i}^{H}\left(\mathbf{z}_{i}-\mathbf{x}\right)+\sum_{i=1}^{m}\left\|\mathbf{z}_{i}-\mathbf{x}\right\|^2\right)
\end{equation}$$

应用对偶上升法，可通过如下算法进行求解：
$$\begin{align}
		\mathbf{x}^{k+1}\;\leftarrow\;&\arg\min L_{\rho}\left(\mathbf{x},\mathbf{z}^{k},\mathbf{u}^{k}\right)\\
		\mathbf{z}_{i}^{k+1}\;\leftarrow\;&\arg\min L_{\rho}\left(\mathbf{z}_{i},\mathbf{x}^{k+1},\mathbf{u}^{k}\right)\\
									&\;\text{s.t.}\quad\mathbf{z}_{i}^{H}\mathbf{A}_{i}\mathbf{z}_{i}-2\mathfrak{R}\left\{\mathbf{b}_{i}\mathbf{z}_{i}\right\}\leq c_{i}\notag\\
		\mathbf{u}_{i}^{k+1}\;\leftarrow\;&\mathbf{u}_{i}^{k}+\nabla_{\mathbf{u}_{i}}L_{\rho}\left(\mathbf{u},\mathbf{x}^{k+1},\mathbf{z}^{k+1}\right)
	\end{align}$$

其中$\nabla_{\mathbf{u}_{i}}L_{\rho}\left(\mathbf{u},\mathbf{x}^{k+1},\mathbf{z}^{k+1}\right)$表示增广拉格朗日函数关于$\mathbf{u}_{i}$的梯度，因为拉格朗日乘子是采用梯度下降法进行更新的。接下来对各变量的更新进行详细解读。
<br>

#### 3.2.1. 变量 $\mathbf{x}$ 的更新
变量 $\mathbf{x}$ 的更新需要对$\arg\min L_{\rho}\left(\mathbf{x},\mathbf{z}^{k},\mathbf{u}^{k}\right)$进行求解。为此，写出$ L_{\rho}\left(\mathbf{x},\mathbf{z}^{k},\mathbf{u}^{k}\right)$关于$\mathbf{x}$的一阶最优性条件，即 [^2]
[^2]:关于$\mathbf{b}_0$那一项的求导为何没有2，这是因为$2\mathfrak{R}(\mathbf{b}_{0}^{H}\mathbf{x})=\mathbf{b}_{0}^{H}\mathbf{x}+\mathbf{x}^{H}\mathbf{b}_{0}$，$\mathbf{x}^H$和$\mathbf{x}$应该视为两个独立的变量。

$$\begin{equation}
	\begin{aligned}
		\nabla_{\mathbf{x}} L_{\rho}\left(\mathbf{x},\mathbf{z}^{k},\mathbf{u}^{k}\right)=&\mathbf{A}_{0}\mathbf{x}-\mathbf{b}_{0}-\rho\sum_{i=1}^{m}\mathbf{u}_{i}-\rho\sum_{i=1}^{m}\left(\mathbf{z}_{i}-\mathbf{x}\right)\\
		=&\mathbf{A}_{0}\mathbf{x}-\mathbf{b}_{0}-\rho\sum_{i=1}^{m}\left(\mathbf{u}_{i}+\mathbf{z}_{i}-\mathbf{x}\right)\\
		=&\left(\mathbf{A}_{0}+m\rho\mathbf{I}\right)\mathbf{x}-\mathbf{b}_{0}-\rho\sum_{i=1}^{m}\left(\mathbf{u}_{i}+\mathbf{z}_{i}\right)=0
	\end{aligned}
\end{equation}$$

整理可得
$$\begin{equation}
	\mathbf{x}=\left(\mathbf{A}_{0}+m\rho\mathbf{I}\right)^{-1}\left(\mathbf{b}_{0}+\rho\sum_{i=1}^{m}\left(\mathbf{u}_{i}+\mathbf{z}_{i}\right)\right)
\end{equation}$$
因此\eqref{eq:xk+1}的完整形式为
$$\begin{equation}
	\mathbf{x}^{k+1}\;\leftarrow\;\left(\mathbf{A}_{0}+m\rho\mathbf{I}\right)^{-1}\left(\mathbf{b}_{0}+\rho\sum_{i=1}^{m}\left(\mathbf{u}_{i}^{k}+\mathbf{z}_{i}^{k}\right)\right)
\end{equation}$$
<br>

#### 3.2.2. 变量 $\mathbf{z}_{i}$ 的更新
根据前面\eqref{eq:zk+1}的表达式，$\mathbf{z}_{i}$的更新涉及到一个带约束问题的求解。对于该目标函数，我们只需要优化带$\mathbf{z}_{i}$的项。回到公式\eqref{eq:arguLagrange}中，保留带$\mathbf{z}_{i}$的项，目标函数可简化为
$$\begin{equation}
	f(\mathbf{z}_{i})=\frac{\rho}{2}\left(\left\|\mathbf{z}_{i}-\mathbf{x}\right\|^2+2\mathbf{u}_{i}^{H}\left(\mathbf{z}_{i}-\mathbf{x}\right)\right)
\end{equation}$$
由于常数$\frac{\rho}{2}$并不影响优化结果，首先将其去除；另外，在优化$\mathbf{z}_{i}$时可将$\mathbf{u}_{i}$视为常数，我们增加一个项$\left\|\mathbf{u}_{i}\right\|^2$对其进行配方，目标函数进一步等价为
$$\begin{equation}
	\begin{aligned}
		f(\mathbf{z}_{i})=&\left\|\mathbf{z}_{i}-\mathbf{x}\right\|^2+2\mathbf{u}_{i}^{H}\left(\mathbf{z}_{i}-\mathbf{x}\right)+\left\|\mathbf{u}_{i}\right\|^2\\
		=&\left\|\mathbf{z}_{i}-\mathbf{x}+\mathbf{u}_{i}\right\|^2
	\end{aligned}
\end{equation}$$
因此\eqref{eq:zk+1}变为
$$\begin{equation}
	\begin{aligned}
		\mathbf{z}_{i}^{k+1}\;\leftarrow\;\arg\min &\left\|\mathbf{z}_{i}-\mathbf{x}^{k+1}+\mathbf{u}_{i}^{k}\right\|^2\\
		\;\text{s.t.}\quad&\mathbf{z}_{i}^{H}\mathbf{A}_{i}\mathbf{z}_{i}-2\mathfrak{R}\left\{\mathbf{b}_{i}\mathbf{z}_{i}\right\}\leq c_{i}
	\end{aligned}
\end{equation}$$
对于该子问题，我们后续再讲解求解流程。
<br>

#### 3.2.3. 变量 $\mathbf{u}_{i}$ 的更新
如前面所述，$\nabla_{\mathbf{u}_{i}}L_{\rho}\left(\mathbf{u},\mathbf{x}^{k+1},\mathbf{z}^{k+1}\right)$表示增广拉格朗日函数关于$\mathbf{u}_{i}$的梯度，即
$$\begin{equation}
	\nabla_{\mathbf{u}_{i}}L_{\rho}\left(\mathbf{u},\mathbf{x}^{k+1},\mathbf{z}^{k+1}\right)=\mathbf{z}_{i}-\mathbf{x}
\end{equation}$$
因此\eqref{eq:uk+1}的完整形式为
$$\begin{equation}
	\mathbf{u}_{i}^{k+1}\;\leftarrow\;\mathbf{u}_{i}^{k}+\mathbf{z}_{i}^{k+1}-\mathbf{x}^{k+1}
\end{equation}$$

总结上述更新式，采用ADMM求解QCQP的更新流程为
$$\begin{align}
		\mathbf{x}^{k+1}\;\leftarrow\;&\left(\mathbf{A}_{0}+m\rho\mathbf{I}\right)^{-1}\left(\mathbf{b}_{0}+\rho\sum_{i=1}^{m}\left(\mathbf{u}_{i}^{k}+\mathbf{z}_{i}^{k}\right)\right)\\
		\mathbf{z}_{i}^{k+1}\;\leftarrow\;&\arg\min \left\|\mathbf{z}_{i}-\mathbf{x}^{k+1}+\mathbf{u}_{i}^{k}\right\|^2\\
		&\;\text{s.t.}\quad\mathbf{z}_{i}^{H}\mathbf{A}_{i}\mathbf{z}_{i}-2\mathfrak{R}\left\{\mathbf{b}_{i}\mathbf{z}_{i}\right\}\leq c_{i}\notag\\
		\mathbf{u}_{i}^{k+1}\;\leftarrow\;&\mathbf{u}_{i}^{k}+\mathbf{z}_{i}^{k+1}-\mathbf{x}^{k+1}
	\end{align}$$

### 3.3. QCQP-1 子问题的求解
本小节讲解如何求解子问题\eqref{eq:subproblem}，这是一个QCQP-1问题。我们去除下标，将其重写为如下形式：
$$\begin{equation}
	\begin{aligned}
		\min_{\mathbf{z}}\quad&\left\|\mathbf{z}-\boldsymbol{\zeta}\right\|^2\\
		\text{s.t.}\quad&\mathbf{z}^{H}\mathbf{A}\mathbf{z}-2\mathfrak{R}\left\{\mathbf{b}^{H}\mathbf{z}\right\}\leq c
	\end{aligned}
\end{equation}$$
考虑最一般的情况，$\operatorname{rank}(\mathbf{A})>1$，$\mathbf{b}\neq0$。为了方便求解，对$\mathbf{A}$进行特征值分解，即$\mathbf{A}=\mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^H$，令$\tilde{\mathbf{z}}=\mathbf{Q}^H\mathbf{z}$，$\tilde{\boldsymbol{\zeta}}=\mathbf{Q}^{H}\boldsymbol{\zeta}$，以及$\mathbf{b}=\mathbf{Q}^H\mathbf{b}$，上述问题等效为
$$\begin{equation}
	\begin{aligned}
		\min_{\mathbf{z}}\quad&\left\|\tilde{\mathbf{z}}-\tilde{\boldsymbol{\zeta}}\right\|^2\\
		\text{s.t.}\quad&\tilde{\mathbf{z}}^{H}\boldsymbol{\Lambda}\tilde{\mathbf{z}}-2\mathfrak{R}\left\{\tilde{\mathbf{b}}^{H}\tilde{\mathbf{z}}\right\}\leq c
	\end{aligned}
\end{equation}$$

首先写出该问题的拉格朗日函数
$$\begin{equation}
	L(\tilde{\mathbf{z}},\mu)=\left\|\tilde{\mathbf{z}}-\tilde{\boldsymbol{\zeta}}\right\|^2+\mu\left(\tilde{\mathbf{z}}^{H}\boldsymbol{\Lambda}\tilde{\mathbf{z}}-2\mathfrak{R}\left\{\tilde{\mathbf{b}}^{H}\tilde{\mathbf{z}}\right\}-c\right)
\end{equation}$$
该问题可通过其KKT条件进行求解：
$$\begin{equation}\begin{cases}
		\text{对偶可行条件：}\mu\geq0\\
		\text{原问题可行条件：}\tilde{\mathbf{z}}^{H}\boldsymbol{\Lambda}\tilde{\mathbf{z}}-2\mathfrak{R}\left\{\tilde{\mathbf{b}}^{H}\tilde{\mathbf{z}}\right\}\leq c\\
		\text{互补松弛条件：}\mu\left(\tilde{\mathbf{z}}^{H}\boldsymbol{\Lambda}\tilde{\mathbf{z}}-2\mathfrak{R}\left\{\tilde{\mathbf{b}}^{H}\tilde{\mathbf{z}}\right\}-c\right)=0\\
		\text{一阶最优性条件：}\nabla_{\tilde{\mathbf{z}}} L(\tilde{\mathbf{z}},\mu)=0
	\end{cases}
\end{equation}$$
拉格朗日函数关于$\mathbf{z}$的求导写为
$$\begin{equation}
	\nabla_{\tilde{\mathbf{z}}} L(\tilde{\mathbf{z}},\mu)=\tilde{\mathbf{z}}-\tilde{\boldsymbol{\zeta}}+\mu\left(\boldsymbol{\Lambda}\tilde{\mathbf{z}}-\tilde{\mathbf{b}}\right)=0
\end{equation}$$
解得
$$\begin{equation}
	\tilde{\mathbf{z}}=\left(\mathbf{I}+\mu\boldsymbol{\Lambda}\right)^{-1}\left(\tilde{\boldsymbol{\zeta}}+\mu\tilde{\mathbf{b}}\right)
\end{equation}$$
根据互补松弛条件，当 $\mu=0$ 代入后满足 $\tilde{\mathbf{z}}^{H}\boldsymbol{\Lambda}\tilde{\mathbf{z}}-2\mathfrak{R}\left\{\tilde{\mathbf{b}}^{H}\tilde{\mathbf{z}}\right\}<c$ 时，那么最优的拉格朗日乘子为$\mu^{*}=0$，$\tilde{\mathbf{z}}^{*}=\tilde{\boldsymbol{\zeta}}$；否则可知$\mu^{*}>0$，需根据互补松弛条件求解$\mu^{*}$。

$\mu^{*}$的求解过程如下：根据互补松弛条件可知，当$\mu^{*}>0$时，有
$$\begin{equation}
	\tilde{\mathbf{z}}^{H}\boldsymbol{\Lambda}\tilde{\mathbf{z}}-2\mathfrak{R}\left\{\tilde{\mathbf{b}}^{H}\tilde{\mathbf{z}}\right\}-c=0
\end{equation}$$
成立，将\eqref{eq:tildez}的结果代入，有
$$\begin{equation}
	\phi(\mu)=\sum_{k=1}^{n}\lambda_{k}\left|\frac{\tilde{\zeta}_{k}+\mu\tilde{b}_{k}}{1+\mu\lambda_{k}}\right|^2-2\mathfrak{R}\left\{\sum_{i=1}^{n}\tilde{b}_{k}\frac{\tilde{\zeta}_{k}+\mu\tilde{b}_{k}}{1+\mu\lambda_{k}}\right\}-c=0
\end{equation}$$
该式子可通过二分法或牛顿迭代法求解。