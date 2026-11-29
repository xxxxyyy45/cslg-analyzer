# 二维共线自旋层群判定

输入含真空层的 VASP POSCAR 和按原子顺序排列的磁矩，即可分析二维共线磁序。在线版显示匹配到的群名和项目表内编号，以及磁性类别、带符号对称操作和 SSE、SNE 判据。[打开在线判定工具](https://xxxxyyy45.github.io/cslg-analyzer/)

## 使用方法

1. 上传 POSCAR 或 CONTCAR，或粘贴其全文。晶胞前两个矢量张成周期层面，第三个矢量跨越真空层。支持 Direct、Cartesian 和 Selective dynamics。VASP 4 格式可另外填写元素顺序。
2. 按 POSCAR 中的原子顺序填写有正负号的标量磁矩（单位 μB）。使用同一自旋量子化轴，非磁性原子可以填 `0`。接受 `4*0` 这样的 VASP 重复写法。
3. 运行判定。如果弛豫后的近似对称性对容差敏感，在几何和磁矩容差的合理范围内交叉核对。

磁性分类采用共线、无 SOC 模型。POSCAR 原文和逐原子磁矩均在浏览器中处理。在线匹配只发送已识别的对称操作、晶格和匹配容差，服务端从私有群表返回单个匹配结果。接口限制查询频率。本地静态版直接显示输入结构的带符号操作集。磁矩全部落在零阈值内时，网页按普通层群分析。

SSE 和 SNE 主结果采用非相对论对称线性自旋输运张量，适用于速度乘积形式的带内输运模型。补充结果采用一般面内张量，仅施加带符号空间操作的协变约束。两项结果均表示在给定模型下的对称性许可，响应的大小和实际非零方向需要材料计算或实验验证。

## 本地运行

在此目录启动静态文件服务，再访问 [本地页面](http://127.0.0.1:8000/)。

```powershell
py -m http.server 8000 --bind 127.0.0.1
```

## GitHub Pages

发布静态版时，GitHub 仓库只需包含 `.nojekyll`、`index.html`、`app.js`、`styles.css`、`symmetry.js` 和 `README.md`。私有群表由服务端部署保管。在仓库的 **Settings → Pages** 中选择 **Deploy from a branch**，发布源选 `main` 和 `/(root)`。[GitHub Pages 发布文档](https://docs.github.com/en/pages/getting-started-with-github-pages/configuring-a-publishing-source-for-your-github-pages-site)
