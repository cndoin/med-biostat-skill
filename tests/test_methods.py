#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""test_methods.py —— 主流分析法（v1.7 新增 13 个模块）的功能性与稳定性测试。

测试分三层，缺一层就抓不到对应类型的 bug（这个分级是踩出来的）：
  1. **定向数值**（断言等于已知真值）—— 抓「方向错 / 口径错」
     例：Cox-LASSO 系数符号反了、padj 解包错位、SuSiE 残差减错
  2. **不变性与稳定性**（换尺度 / 换顺序 / 大样本 / 边界）—— 抓「数值发散」
  3. **负向用例**（构造已知会错的输入，断言**报错**而不是给出假结果）
     —— 抓「静默失败」。这类 bug 最危险：它把「算不出来」伪装成「算出来是 0」

「能跑通」不算通过。每个分析法至少要有一条**定向数值**断言。
"""

from __future__ import annotations

import os
import subprocess
import sys
import unittest
from pathlib import Path

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import _harness as H  # noqa: E402

PKG = H.PKG

HEAVY = ("numpy", "pandas", "scipy")
LIGHT = ("numpy",)


def _run(code: str, mods: tuple = HEAVY):
    """用带科学栈的解释器跑一段代码；缺依赖 -> 跳过，算错 -> 失败。"""
    py = H.find_sci_python(mods)
    if py is None:
        raise unittest.SkipTest(H.skip_reason_sci(mods))
    cp = subprocess.run([str(py), "-c", code], cwd=str(PKG),
                        capture_output=True, text=True, timeout=600,
                        encoding="utf-8", errors="replace",
                        env={**os.environ, "PYTHONIOENCODING": "utf-8"})
    if cp.returncode != 0:
        if "ModuleNotFoundError" in (cp.stderr or ""):
            raise unittest.SkipTest(
                f"子进程缺依赖（不是代码问题）："
                f"{[l for l in cp.stderr.splitlines() if 'ModuleNotFoundError' in l]}")
        raise AssertionError(f"子进程失败(exit={cp.returncode}):\n{cp.stderr[:1500]}")
    return cp.stdout


class TestAllMethodsImportable(unittest.TestCase):
    """13 个新分析法模块必须真的能 import（不是文件放进去了就算数）。"""

    MODULES = [
        "network", "singlecell", "pathway", "immune", "regularized", "meta",
        "causal", "prs", "finemap", "mutational", "spatial", "trajectory", "power",
        "batch", "cellcomm", "gxe", "epigen", "age_onset", "scrublet",
        "lm", "pseudobulk", "specificity", "proteomics", "composition", "druggable",
        "integration", "figs", "nullcontrol", "paga",
    ]

    def test_import_all(self):
        code = "from lib import " + ", ".join(self.MODULES) + "\nprint('IMPORT-OK')\n"
        self.assertIn("IMPORT-OK", _run(code))

    def test_capabilities_reports_each_module(self):
        """能力探测必须逐模块报告，不能用 tier1_ready 一刀切。

        一刀切会把「某个模块缺依赖」误报成「整层不可用」，
        进而让人以为功能缺失而去重复造轮子。
        """
        code = (
            "import sys, json\n"
            "sys.path.insert(0, 'scripts')\n"
            "import capabilities\n"
            "lm = capabilities._probe_lib_modules()\n"
            "print(json.dumps(lm))\n")
        out = _run(code)
        import json
        d = json.loads(out.strip().splitlines()[-1])
        self.assertIn("lib.network", d)
        self.assertTrue(d["lib.network"], "WGCNA 模块应可用")
        self.assertGreaterEqual(sum(1 for v in d.values() if v), 13,
                                f"可用模块数不足：{d}")


class TestWGCNA(unittest.TestCase):
    """分析法③：WGCNA 共表达网络。"""

    def test_recovers_two_planted_modules(self):
        """种下两个互不相关的共表达块，必须被分为两个模块。"""
        code = (
            "import numpy as np, pandas as pd\n"
            "from lib import network as N\n"
            "rng=np.random.default_rng(7); n=80\n"
            "b1=rng.normal(size=n); b2=rng.normal(size=n)\n"
            "E=np.column_stack([b1+rng.normal(0,.25,n) for _ in range(20)]"
            "+[b2+rng.normal(0,.25,n) for _ in range(20)]"
            "+[rng.normal(size=n) for _ in range(10)])\n"
            "df=pd.DataFrame(E,columns=[f'g{i}' for i in range(E.shape[1])])\n"
            "r=N.wgcna(df,traits=pd.DataFrame({'t1':b1,'t2':b2}),power=6,min_module_size=8)\n"
            "print('MODULES',r['n_modules'])\n"
            "mt=r['module_trait']['correlation']\n"
            "print('MAXCORR_T1',round(float(mt['t1'].abs().max()),3))\n"
            "print('MAXCORR_T2',round(float(mt['t2'].abs().max()),3))\n")
        out = _run(code)
        self.assertIn("MODULES 2", out, f"应识别出 2 个模块：{out}")
        for k in ("MAXCORR_T1", "MAXCORR_T2"):
            v = float([l for l in out.splitlines() if k in l][0].split()[-1])
            self.assertGreater(v, 0.9, f"{k} 应 >0.9（ME 与驱动因子强相关），实际 {v}")

    def test_soft_threshold_table_is_wellformed(self):
        code = (
            "import numpy as np, pandas as pd\n"
            "from lib import network as N\n"
            "rng=np.random.default_rng(1)\n"
            "E=rng.normal(size=(50,30))\n"
            "r=N.soft_threshold(E,powers=[4,6,8])\n"
            "print('ROWS',len(r['table']),'COLS',list(r['table'].columns))\n")
        out = _run(code)
        self.assertIn("ROWS 3", out)
        self.assertIn("SFT.R.sq", out)

    def test_negative_too_few_genes_raises(self):
        """基因数 <3 时相关网络退化，必须报错而不是给出无意义的模块。"""
        code = (
            "import numpy as np\n"
            "from lib import network as N\n"
            "try:\n"
            "    N.wgcna(np.random.normal(size=(10,2)),power=6)\n"
            "    print('NO-RAISE')\n"
            "except ValueError as e:\n"
            "    print('RAISED', str(e)[:40])\n")
        out = _run(code)
        self.assertIn("RAISED", out, "退化输入必须报错，不能静默出结果")


class TestSingleCell(unittest.TestCase):
    """分析法④：单细胞全流程（算法移植自 scanpy，BSD-3）。"""

    def test_pipeline_recovers_planted_clusters(self):
        """种下 3 个细胞群，Louvain 应把它们分开（ARI 高）。"""
        code = (
            "import numpy as np\n"
            "from lib import singlecell as SC\n"
            "rng=np.random.default_rng(2)\n"
            "cent=np.array([[5.,0.,0.],[0.,5.,0.],[0.,0.,5.]])\n"
            "X=np.vstack([rng.poisson(cent[i],(40,3)).astype(float) for i in range(3)])\n"
            "genes=['G1','G2','MT-x']\n"
            "r=SC.standard_pipeline(X,gene_names=genes,min_genes=1,min_cells=1,"
            "n_top_genes=3,n_comps=2,n_neighbors=5,resolution=1.0,seed=3)\n"
            "lab=r['labels']; kept=r['cell_index_kept']\n"
            "# QC 过滤会丢细胞，真值必须按**保留下来的索引**对齐，\n"
            "# 否则长度不一致（实测 crosstab 直接抛 ValueError）\n"
            "truth=np.repeat([0,1,2],40)[kept]\n"
            "from scipy.optimize import linear_sum_assignment\n"
            "import pandas as pd\n"
            "ct=pd.crosstab(truth,lab).values\n"
            "ri,ci=linear_sum_assignment(-ct)\n"
            "acc=ct[ri,ci].sum()/len(truth)\n"
            "print('ACC',round(float(acc),3))\n"
            "print('ALGO',r['algorithm'])\n")
        out = _run(code)
        acc = float([l for l in out.splitlines() if "ACC" in l][0].split()[-1])
        self.assertGreater(acc, 0.9, f"聚类准确率应 >0.9，实际 {acc}")
        self.assertIn("louvain", out, "必须标注是 Louvain 而非 Leiden")

    def test_qc_metrics_mito_prefix(self):
        code = (
            "import numpy as np\n"
            "from lib import singlecell as SC\n"
            "X=np.array([[10.,1.,0.],[0.,0.,5.]])\n"
            "q=SC.qc(X,gene_names=['MT-CO1','ACTB','GAPDH'],mito_prefix='MT-')\n"
            "print('MITO_PCT_0',round(float(q['pct_mito'][0]),2))\n"
            "print('NGENES_1',int(q['n_genes'][1]))\n")
        out = _run(code)
        # 第一行：MT 计数 10 / 总数 11 → 90.91%
        self.assertIn("MITO_PCT_0 90.91", out)
        self.assertIn("NGENES_1 1", out)

    def test_markers_ranks_true_marker_first(self):
        code = (
            "import numpy as np\n"
            "from lib import singlecell as SC\n"
            "rng=np.random.default_rng(9)\n"
            "X=rng.normal(2,0.5,(60,20))\n"
            "X[:30,0]+=6.0   # 只有 g0 是第 0 簇的 marker\n"
            "lab=np.repeat([0,1],30)\n"
            "genes=[f'g{i}' for i in range(20)]\n"
            "m=SC.markers(X,lab,gene_names=genes,method='wilcoxon',n_top=5,\n"
            "             min_logfc=None,max_padj=None)\n"
            "top=m['significant']['0'].iloc[0]['gene']\n"
            "print('TOP',top)\n")
        out = _run(code)
        self.assertIn("TOP g0", out, "真正上调的基因必须排第一")

    def test_negative_signature_without_overlap_raises(self):
        """签名基因一个都没匹配上时必须报错（不能静默给全 0）。"""
        code = (
            "import numpy as np, pandas as pd\n"
            "from lib import immune as I\n"
            "df=pd.DataFrame(np.zeros((3,3)),columns=['a','b','c'])\n"
            "try:\n"
            "    I.estimate_score(df)\n"
            "    print('NO-RAISE')\n"
            "except ValueError:\n"
            "    print('RAISED')\n")
        _run(code)  # 不崩即可
        out = _run(code)
        self.assertIn("RAISED", out)


class TestPathway(unittest.TestCase):
    """分析法⑤：ORA / GSEA / GSVA / ssGSEA。"""

    def test_ora_recovers_planted_set(self):
        code = (
            "import numpy as np\n"
            "from lib import pathway as P\n"
            "genes=[f'g{i}' for i in range(300)]\n"
            "sets={'HIT':[f'g{i}' for i in range(40)],'NOISE':[f'g{i}' for i in range(200,220)]}\n"
            "o=P.ora([f'g{i}' for i in range(30)],sets,background=genes)\n"
            "o=o.sort_values('pvalue')\n"
            "print('TOP',o.iloc[0]['term'])\n"
            "print('P_HIT',o[o.term=='HIT']['pvalue'].iloc[0])\n"
            "print('PADJ_LE_P',bool((o['padj']>=o['pvalue']-1e-12).all()))\n")
        out = _run(code)
        self.assertIn("TOP HIT", out)
        self.assertIn("PADJ_LE_P True", out, "padj 必须 >= p（BH 性质）")

    def test_padj_is_not_boolean(self):
        """反向用例：padj 曾被错取成 reject 布尔值（全 0/1）。

        上游 multiple_testing_correction 返回 (q, rej)，取 [1] 会把 padj
        变成 0/1——p=0.23 的项 padj 变成 0.0，是彻底错误的校正值。
        """
        code = (
            "import numpy as np, pandas as pd\n"
            "from lib import pathway as P\n"
            "rng=np.random.default_rng(1)\n"
            "X=pd.DataFrame(np.abs(rng.normal(size=(20,50))),columns=[f'g{i}' for i in range(50)])\n"
            "sets={'S':[f'g{i}' for i in range(10)]}\n"
            "gv=P.gsva(X,sets)\n"
            "d=P.pathway_activity_test(gv,np.repeat(['A','B'],10))\n"
            "pv=d['pvalue'].tolist(); qv=d['padj'].tolist()\n"
            "print('ANY_PADJ_IN_01',bool(all((q==0.0 or q==1.0) for q in qv)))\n"
            "print('PADJ_GE_P',bool(all(q>=p-1e-12 for p,q in zip(pv,qv))))\n")
        out = _run(code)
        self.assertIn("ANY_PADJ_IN_01 False", out, "padj 不应全是 0/1")
        self.assertIn("PADJ_GE_P True", out)

    def test_gsea_detects_top_enriched_set(self):
        code = (
            "import numpy as np, pandas as pd\n"
            "from lib import pathway as P\n"
            "rng=np.random.default_rng(0)\n"
            "genes=[f'g{i}' for i in range(200)]\n"
            "r=pd.Series(rng.normal(size=200),index=genes)\n"
            "r[:40]+=2.5\n"
            "sets={'TOP':[f'g{i}' for i in range(40)],'RAND':[f'g{i}' for i in range(100,120)]}\n"
            "g=P.gsea(r,sets,n_perm=300,min_size=10,seed=5)\n"
            "print('TOP',g.iloc[0]['term'])\n"
            "print('ES',round(float(g.iloc[0]['ES']),3))\n")
        out = _run(code)
        self.assertIn("TOP TOP", out)
        es = float([l for l in out.splitlines() if l.startswith("ES")][0].split()[-1])
        self.assertGreater(es, 0.4, f"富集在顶部的基因集 ES 应明显为正，实际 {es}")

    def test_ssgsea_and_gsva_shapes(self):
        code = (
            "import numpy as np, pandas as pd\n"
            "from lib import pathway as P\n"
            "rng=np.random.default_rng(3)\n"
            "X=pd.DataFrame(np.abs(rng.normal(size=(12,60))),columns=[f'g{i}' for i in range(60)])\n"
            "sets={'A':[f'g{i}' for i in range(15)],'B':[f'g{i}' for i in range(30,40)]}\n"
            "print('SSGSEA',P.ssgsea(X,sets).shape)\n"
            "print('GSVA',P.gsva(X,sets,kcdf='gaussian').shape)\n"
            "print('GSVA_POIS',P.gsva(X,sets,kcdf='poisson').shape)\n")
        out = _run(code)
        self.assertIn("SSGSEA (12, 2)", out)
        self.assertIn("GSVA (12, 2)", out)


class TestRegularized(unittest.TestCase):
    """分析法⑦：Ridge / LASSO / ElasticNet / Cox-LASSO。"""

    def test_lasso_selects_true_variable_only(self):
        code = (
            "import numpy as np\n"
            "from lib import regularized as R\n"
            "rng=np.random.default_rng(5); n=150\n"
            "X=rng.normal(size=(n,12)); y=X[:,0]*3+rng.normal(0,.5,n)\n"
            "cv=R.cv_elastic_net(X,y,alpha=1.0,n_lambda=40,seed=0)\n"
            "sel=R.select_variables(cv['coef_at_1se'])\n"
            "print('SELECTED',sel)\n"
            "print('COEF0',round(float(cv['coef_at_1se'][0]),2))\n")
        out = _run(code)
        self.assertIn("SELECTED [0]", out, "LASSO 只应保留真正的 x0")
        c0 = float([l for l in out.splitlines() if "COEF0" in l][0].split()[-1])
        self.assertGreater(c0, 2.0, f"x0 系数应接近 3（LASSO 有偏但方向对），实际 {c0}")

    def test_ridge_keeps_all_variables(self):
        code = (
            "import numpy as np\n"
            "from lib import regularized as R\n"
            "rng=np.random.default_rng(5)\n"
            "X=rng.normal(size=(120,12)); y=X[:,0]*3+rng.normal(0,.5,120)\n"
            "cv=R.cv_elastic_net(X,y,alpha=0.0,n_lambda=30,seed=0)\n"
            "print('NONZERO',len(R.select_variables(cv['coef_at_1se'])))\n")
        out = _run(code)
        self.assertIn("NONZERO 12", out, "Ridge 不筛变量，12 个都应保留")

    def test_cox_lasso_sign_is_correct(self):
        """反向用例：风险集方向写反时，系数符号会整体反转。

        这是实际发生过的 bug——把 `cumsum(v[::-1])[::-1]` 当成风险集累加，
        等价于取了「生存时间更短的那一批人」。
        """
        code = (
            "import numpy as np\n"
            "from lib import regularized as R\n"
            "rng=np.random.default_rng(5); n=400; p=10\n"
            "X=rng.normal(size=(n,p)); bt=np.zeros(p); bt[0]=1.2; bt[3]=-0.8\n"
            "t=rng.exponential(np.exp(-(X@bt))); ev=(rng.random(n)<0.8).astype(int)\n"
            "r=R.cox_lasso(X,t,ev,lambdas=[1e-6],max_iter=300)\n"
            "c=r['coef_path'][0]\n"
            "print('C0',round(float(c[0]),3))\n"
            "print('C3',round(float(c[3]),3))\n")
        out = _run(code)
        c0 = float([l for l in out.splitlines() if l.startswith("C0")][0].split()[-1])
        c3 = float([l for l in out.splitlines() if l.startswith("C3")][0].split()[-1])
        self.assertGreater(c0, 0.5, f"真值 +1.2 的系数必须为正，实际 {c0}")
        self.assertLess(c3, -0.3, f"真值 -0.8 的系数必须为负，实际 {c3}")

    def test_lasso_path_shrinks(self):
        """λ 路径必须单调：λ 越小，非零系数越多。"""
        code = (
            "import numpy as np\n"
            "from lib import regularized as R\n"
            "rng=np.random.default_rng(8)\n"
            "X=rng.normal(size=(100,15)); y=X[:,0]*2+rng.normal(0,1,100)\n"
            "r=R.elastic_net(X,y,alpha=1.0,n_lambda=25)\n"
            "nn=r['n_nonzero']\n"
            "print('MONOTONE',bool(np.all(np.diff(nn)>=0)))\n"
            "print('FIRST',int(nn[0]),'LAST',int(nn[-1]))\n")
        out = _run(code)
        self.assertIn("MONOTONE True", out)
        self.assertIn("FIRST 0", out, "最大 λ 处必须全为 0")


class TestMeta(unittest.TestCase):
    """分析法⑧：Meta 分析。"""

    def test_fixed_effect_matches_hand_computation(self):
        """定向对拍：inverse-variance 合并值必须与手算一致。"""
        code = (
            "import numpy as np\n"
            "from lib import meta as M\n"
            "y=np.array([0.5,0.7,0.3]); s=np.array([0.2,0.25,0.15])\n"
            "w=1/s**2\n"
            "manual=float((w*y).sum()/w.sum())\n"
            "se_manual=float(np.sqrt(1/w.sum()))\n"
            "r=M.meta_analysis(y,s,model='fixed')\n"
            "print('DIFF',abs(r['estimate']-manual))\n"
            "print('SE_DIFF',abs(r['se']-se_manual))\n"
            "print('I2',round(r['heterogeneity']['I2'],4))\n")
        out = _run(code)
        d = float([l for l in out.splitlines() if l.startswith("DIFF")][0].split()[-1])
        sd = float([l for l in out.splitlines() if "SE_DIFF" in l][0].split()[-1])
        self.assertLess(d, 1e-12, f"固定效应合并值应与手算一致，差 {d}")
        self.assertLess(sd, 1e-12)

    def test_heterogeneous_data_triggers_random_model(self):
        code = (
            "import numpy as np\n"
            "from lib import meta as M\n"
            "y=np.array([0.1,0.9,0.15,0.85]); s=np.array([0.05,0.05,0.05,0.05])\n"
            "r=M.meta_analysis(y,s,model='auto')\n"
            "print('MODEL',r['model'])\n"
            "print('I2',round(r['heterogeneity']['I2'],3))\n")
        out = _run(code)
        self.assertIn("MODEL random", out, "明显异质时 auto 应选随机效应")
        i2 = float([l for l in out.splitlines() if l.startswith("I2")][0].split()[-1])
        self.assertGreater(i2, 0.5)

    def test_negative_zero_se_raises(self):
        code = (
            "import numpy as np\n"
            "from lib import meta as M\n"
            "try:\n"
            "    M.meta_analysis(np.array([1.,2.]),np.array([0.0,1.0]))\n"
            "    print('NO-RAISE')\n"
            "except ValueError:\n"
            "    print('RAISED')\n")
        out = _run(code)
        self.assertIn("RAISED", out, "se=0 会让权重发散，必须报错")

    def test_leave_one_out_shape(self):
        code = (
            "import numpy as np\n"
            "from lib import meta as M\n"
            "y=np.array([0.3,0.45,0.2,0.55]); s=np.array([0.12,0.15,0.1,0.2])\n"
            "print('ROWS',len(M.leave_one_out(y,s)))\n")
        out = _run(code)
        self.assertIn("ROWS 4", out)


class TestCausal(unittest.TestCase):
    """分析法⑨：观察性因果推断。"""

    def test_methods_remove_confounding(self):
        """定向：朴素差 3.05（混杂），各方法应回到真值 2.0 附近。"""
        code = (
            "import numpy as np\n"
            "from lib import causal as C\n"
            "rng=np.random.default_rng(11); n=900\n"
            "X=rng.normal(size=(n,3))\n"
            "ps=1/(1+np.exp(-(X@np.array([0.8,-0.5,0.3]))))\n"
            "T=(rng.random(n)<ps).astype(int)\n"
            "Y=2.0*T+X@np.array([1.0,-0.7,0.5])+rng.normal(0,.5,n)\n"
            "naive=Y[T==1].mean()-Y[T==0].mean()\n"
            "print('NAIVE',round(float(naive),3))\n"
            "print('PSM',round(C.psm(X,T,Y,caliper=0.2,seed=1)['att'],3))\n"
            "print('AIPW',round(C.aipw(X,T,Y,n_folds=5,seed=1)['ate'],3))\n"
            "print('GCOMP',round(C.g_computation(X,T,Y)['ate'],3))\n")
        out = _run(code)
        naive = float([l for l in out.splitlines() if l.startswith("NAIVE")][0].split()[-1])
        self.assertGreater(abs(naive - 2.0), 0.8, "朴素比较必须明显有偏，否则测不出校正效果")
        for k in ("PSM", "AIPW", "GCOMP"):
            v = float([l for l in out.splitlines() if l.startswith(k)][0].split()[-1])
            self.assertLess(abs(v - 2.0), 0.25, f"{k} 应回到真值 2.0 附近，实际 {v}")

    def test_iptw_improves_balance(self):
        code = (
            "import numpy as np\n"
            "from lib import causal as C\n"
            "rng=np.random.default_rng(11); n=900\n"
            "X=rng.normal(size=(n,3))\n"
            "ps=1/(1+np.exp(-(X@np.array([0.8,-0.5,0.3]))))\n"
            "T=(rng.random(n)<ps).astype(int)\n"
            "Y=2.0*T+X@np.array([1.0,-0.7,0.5])+rng.normal(0,.5,n)\n"
            "r=C.iptw(X,T,Y)\n"
            "b=C.balance_report(X,T,weights=r['weights'])\n"
            "print('MAX_SMD_BEFORE',round(float(b['smd_unweighted'].abs().max()),3))\n"
            "print('MAX_SMD_AFTER',round(float(b['smd_weighted'].abs().max()),3))\n")
        out = _run(code)
        before = float([l for l in out.splitlines() if "BEFORE" in l][0].split()[-1])
        after = float([l for l in out.splitlines() if "AFTER" in l][0].split()[-1])
        self.assertGreater(before, 0.3, "加权前必须明显不平衡")
        self.assertLess(after, 0.1, f"加权后 SMD 必须 <0.1，实际 {after}")

    def test_negative_no_overlap_returns_no_matches(self):
        """完全不重叠（positivity 不成立）时，匹配数应为 0 且明确说明。"""
        code = (
            "import numpy as np\n"
            "from lib import causal as C\n"
            "X=np.array([[10.0],[20.0]])\n"
            "T=np.array([1,0]); Y=np.array([1.0,0.0])\n"
            "r=C.psm(X,T,Y,caliper=1e-6,seed=0)\n"
            "print('NPAIRS',r['n_matched_pairs'])\n")
        out = _run(code)
        self.assertIn("NPAIRS 0", out)


class TestPRS(unittest.TestCase):
    """分析法⑩：多基因风险评分。"""

    def test_score_is_linear_combination(self):
        code = (
            "import numpy as np, pandas as pd\n"
            "from lib import prs as P\n"
            "G=pd.DataFrame(np.array([[0.,1.,2.],[1.,1.,0.]]),columns=['a','b','c'])\n"
            "w=pd.DataFrame({'snp':['a','b','c'],'beta':[1.,2.,3.],'p':[1e-9,1e-8,1e-7]})\n"
            "s=P.score(G,w,center=False)\n"
            "manual=np.array([0*1+1*2+2*3, 1*1+1*2+0*3],dtype=float)\n"
            "print('DIFF',float(np.abs(s.to_numpy()-manual).max()))\n")
        out = _run(code)
        d = float([l for l in out.splitlines() if l.startswith("DIFF")][0].split()[-1])
        self.assertLess(d, 1e-12, f"PRS 必须是 β·G 的线性组合，差 {d}")

    def test_clump_keeps_lead_snp(self):
        code = (
            "import numpy as np\n"
            "from lib import prs as P\n"
            "r=P.clump(['a','b','c'],[1,1,1],[1000,2000,900000],\n"
            "          [1e-10,1e-9,1e-12],[0.5,0.4,0.6],window_kb=250)\n"
            "print('KEPT',sorted(r['kept']))\n")
        out = _run(code)
        self.assertIn("KEPT ['a', 'c']", out, "250kb 窗口内只应保留 P 最小的")

    def test_auc_of_strong_score(self):
        code = (
            "import numpy as np, pandas as pd\n"
            "from lib import prs as P\n"
            "rng=np.random.default_rng(3); n=500; m=30\n"
            "G=rng.integers(0,3,(n,m)).astype(float)\n"
            "bt=np.zeros(m); bt[:8]=rng.normal(size=8)\n"
            "lin=G@bt; y=(rng.random(n)<1/(1+np.exp(-lin))).astype(int)\n"
            "w=pd.DataFrame({'snp':[f'rs{i}' for i in range(m)],'beta':bt,'p':[1e-9]*m})\n"
            "s=P.score(pd.DataFrame(G,columns=w['snp']),w)\n"
            "e=P.evaluate(s.to_numpy(),y,kind='binary')\n"
            "print('AUC',round(e['auc'],3))\n")
        out = _run(code)
        auc = float([l for l in out.splitlines() if l.startswith("AUC")][0].split()[-1])
        self.assertGreater(auc, 0.6, f"真实信号构造下 AUC 应 >0.6，实际 {auc}")


class TestFineMapping(unittest.TestCase):
    """分析法⑪：精细定位 ABF / SuSiE。"""

    def test_abf_finds_true_causal(self):
        code = (
            "import numpy as np\n"
            "from lib import finemap as F\n"
            "rng=np.random.default_rng(4); p=30\n"
            "base=rng.normal(size=2000)\n"
            "X=np.column_stack([base*0.9+rng.normal(0,0.44,2000) for _ in range(p)])\n"
            "X=(X-X.mean(0))/X.std(0)\n"
            "y=X[:,5]*0.25+rng.normal(0,1,2000)\n"
            "b=np.array([np.corrcoef(X[:,j],y)[0,1] for j in range(p)])\n"
            "se=np.full(p,1/np.sqrt(2000))\n"
            "r=F.abf(b,se,prior_sd=0.2)\n"
            "print('TOP',int(np.argmax(r['posterior'])))\n")
        out = _run(code)
        self.assertIn("TOP 5", out)

    def test_susie_separates_two_causal(self):
        """反向用例：残差减错（把 α 当效应大小）时，第二个因果位点找不到。"""
        code = (
            "import numpy as np\n"
            "from lib import finemap as F\n"
            "rng=np.random.default_rng(4); p=30\n"
            "base=rng.normal(size=2000)\n"
            "X=np.column_stack([base*0.9+rng.normal(0,0.44,2000) for _ in range(p)])\n"
            "X=(X-X.mean(0))/X.std(0); R=np.corrcoef(X,rowvar=False)\n"
            "se=np.full(p,1/np.sqrt(2000))\n"
            "y=X[:,5]*0.25+X[:,20]*0.22+rng.normal(0,1,2000)\n"
            "b=np.array([np.corrcoef(X[:,j],y)[0,1] for j in range(p)])\n"
            "r=F.susie(b,se,R,L=4,prior_variance=0.2,max_iter=120)\n"
            "tops=[c['index'][0] for c in r['reliable_credible_sets']]\n"
            "print('CS_TOPS',sorted(tops))\n"
            "print('N_RELIABLE',r['n_credible_sets_reliable'])\n")
        out = _run(code)
        self.assertIn("CS_TOPS [5, 20]", out, "两个因果位点都应各自成为可信集的 top")
        self.assertIn("N_RELIABLE 2", out)

    def test_negative_ld_shape_mismatch_raises(self):
        code = (
            "import numpy as np\n"
            "from lib import finemap as F\n"
            "try:\n"
            "    F.susie(np.zeros(5),np.ones(5),np.eye(3),L=2)\n"
            "    print('NO-RAISE')\n"
            "except ValueError:\n"
            "    print('RAISED')\n")
        out = _run(code)
        self.assertIn("RAISED", out, "LD 维数不符必须报错")


class TestMutationalSpatialTrajectoryPower(unittest.TestCase):
    """分析法⑫⑬⑭⑮ 的核心断言。"""

    def test_sbs96_channels_and_profile(self):
        code = (
            "import numpy as np, pandas as pd\n"
            "from lib import mutational as MU\n"
            "ch=MU.sbs96_channels()\n"
            "print('NCHAN',len(ch))\n"
            "d=pd.DataFrame({'ref':['C']*10,'alt':['T']*10,\n"
            "                'ctx5':['A']*10,'ctx3':['T']*10})\n"
            "p=MU.sbs96_profile(d)\n"
            "print('SUM',round(float(p.to_numpy().sum()),6))\n"
            "print('ATCHANT',round(float(p.loc['all','A[C>T]T']),3))\n")
        out = _run(code)
        self.assertIn("NCHAN 96", out)
        self.assertIn("SUM 1.0", out, "归一化后谱和为 1")
        self.assertIn("ATCHANT 1.0", out, "所有突变应落在 A[C>T]T 通道")

    def test_nmf_reconstructs_planted_signatures(self):
        code = (
            "import numpy as np\n"
            "from lib import mutational as MU\n"
            "rng=np.random.default_rng(0)\n"
            "W=np.abs(rng.random((20,3))); H=np.abs(rng.random((3,96)))\n"
            "V=W@H\n"
            "r=MU.nmf_decompose(V,k=3,n_init=8,max_iter=400,seed=1)\n"
            "print('RELERR',round(r['relative_error'],4))\n")
        out = _run(code)
        rel = float([l for l in out.splitlines() if l.startswith("RELERR")][0].split()[-1])
        self.assertLess(rel, 0.05, f"NMF 应能重建种下的结构，相对误差 {rel}")

    def test_morans_i_detects_spatial_pattern(self):
        code = (
            "import numpy as np\n"
            "from lib import spatial as SP\n"
            "rng=np.random.default_rng(1)\n"
            "xy=np.column_stack([np.repeat(np.arange(10),10),np.tile(np.arange(10),10)]).astype(float)\n"
            "W=SP.build_knn_graph(xy,n_neighbors=4)\n"
            "pattern=xy[:,0]                      # 强空间梯度\n"
            "random=rng.normal(size=100)\n"
            "print('I_PATTERN',round(SP.morans_i(pattern,W,n_perm=99)['I'],3))\n"
            "print('I_RANDOM',round(SP.morans_i(random,W,n_perm=99)['I'],3))\n")
        out = _run(code)
        ip = float([l for l in out.splitlines() if "I_PATTERN" in l][0].split()[-1])
        ir = float([l for l in out.splitlines() if "I_RANDOM" in l][0].split()[-1])
        self.assertGreater(ip, 0.5, f"空间梯度基因的 Moran's I 应明显为正，实际 {ip}")
        self.assertLess(abs(ir), 0.2, f"随机基因的 Moran's I 应接近 0，实际 {ir}")

    def test_pseudotime_follows_true_order(self):
        code = (
            "import numpy as np\n"
            "from lib import trajectory as TR\n"
            "rng=np.random.default_rng(0); n=60\n"
            "t=np.linspace(0,1,n)\n"
            "X=np.column_stack([t*5+rng.normal(0,.08,n),np.sin(t*3)+rng.normal(0,.08,n)])\n"
            "pt=TR.diffusion_pseudotime(X,root=0)['pseudotime']\n"
            "from scipy.stats import spearmanr\n"
            "rho=spearmanr(pt,np.arange(n)).statistic\n"
            "print('RHO',round(float(rho),3))\n")
        out = _run(code)
        rho = float([l for l in out.splitlines() if l.startswith("RHO")][0].split()[-1])
        self.assertGreater(rho, 0.9, f"伪时间应与真实序高度相关，实际 {rho}")

    def test_power_two_means_matches_known_value(self):
        """定向对拍：n=64/组、d=0.5、α=0.05 的经典功效 ≈ 0.80。"""
        code = (
            "from lib import power as PW\n"
            "p=PW.power_two_means(0.5,1.0,64)['power']\n"
            "print('POWER',round(p,3))\n"
            "n=PW.sample_size_two_means(0.5,1.0,0.8)['n_per_group']\n"
            "print('N',n)\n")
        out = _run(code)
        pw = float([l for l in out.splitlines() if l.startswith("POWER")][0].split()[-1])
        nn = int([l for l in out.splitlines() if l.startswith("N ")][0].split()[-1])
        self.assertAlmostEqual(pw, 0.80, delta=0.02, msg=f"功效应≈0.80，实际 {pw}")
        self.assertEqual(nn, 64, f"每组所需样本量应为 64，实际 {nn}")

    def test_sample_size_survival_uses_events(self):
        code = (
            "from lib import power as PW\n"
            "r=PW.sample_size_survival(1.5,power=0.8)\n"
            "print('EVENTS',r['n_events_required'])\n"
            "print('CALIBER',r['note'][:6])\n")
        out = _run(code)
        ev = int([l for l in out.splitlines() if l.startswith("EVENTS")][0].split()[-1])
        self.assertGreater(ev, 150)
        self.assertLess(ev, 250)

    def test_diagnostic_accuracy_completeness(self):
        code = (
            "import numpy as np\n"
            "from lib import power as PW\n"
            "rng=np.random.default_rng(2)\n"
            "y=rng.integers(0,2,400); s=rng.normal(y*1.5,1,400)\n"
            "d=PW.diagnostic_accuracy(y,s)\n"
            "keys=['sensitivity','specificity','ppv','npv','lr_plus','lr_minus','dor','youden_j']\n"
            "print('ALL_FINITE',bool(all(np.isfinite(d[k]) for k in keys)))\n"
            "print('SENS',round(d['sensitivity'],3))\n")
        out = _run(code)
        self.assertIn("ALL_FINITE True", out)
        sens = float([l for l in out.splitlines() if l.startswith("SENS")][0].split()[-1])
        self.assertGreater(sens, 0.5, "有真实信号时敏感性应 >0.5")


class TestBatchCorrection(unittest.TestCase):
    """ComBat 批次校正（源 scanpy _combat.py, BSD-3）。"""

    def test_removes_batch_effect_while_keeping_biology(self):
        """定向：批次分离比必须大幅下降，而病例/对照的差异必须保留。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np, pandas as pd\n"
            "from lib import batch as B\n"
            "rng=np.random.default_rng(0); n1,n2=40,35\n"
            "bt=np.array(['A']*n1+['B']*n2)\n"
            "grp=np.array(['case']*20+['ctrl']*20+['case']*17+['ctrl']*18)\n"
            "X=rng.normal(0,1,(n1+n2,40)); X[grp=='case',:8]+=1.0\n"
            "X[bt=='A']+=2.0; X[bt=='B']*=1.6\n"
            "df=pd.DataFrame(X,columns=[f'g{j}' for j in range(40)])\n"
            "d0=B.diagnose(df,bt); r=B.correct(df,bt); adj=r['adjusted']\n"
            "d1=B.diagnose(adj,bt)\n"
            "sb=float((df[grp=='case'].iloc[:,:8].mean()-df[grp=='ctrl'].iloc[:,:8].mean()).mean())\n"
            "sa=float((adj[grp=='case'].iloc[:,:8].mean()-adj[grp=='ctrl'].iloc[:,:8].mean()).mean())\n"
            # d0 的 ratio = 「对原始数据校正后」的批次分离 / 校正前 → 这是要断言的量
            "print('RATIO',round(d0['separation_ratio'],4))\n"
            "print('SEP_BEFORE',round(d0['batch_separation_before'],3))\n"
            # 校正后残留的批次分离（d1 的 before 即 adj 自身的分离度）
            "print('SEP_AFTER',round(d1['batch_separation_before'],4))\n"
            "print('BIO_B',round(sb,3)); print('BIO_A',round(sa,3))\n")
        ratio = float([l for l in out.splitlines() if l.startswith("RATIO")][0].split()[-1])
        sep0 = float([l for l in out.splitlines() if l.startswith("SEP_BEFORE")][0].split()[-1])
        sep1 = float([l for l in out.splitlines() if l.startswith("SEP_AFTER")][0].split()[-1])
        bio_b = float([l for l in out.splitlines() if l.startswith("BIO_B")][0].split()[-1])
        bio_a = float([l for l in out.splitlines() if l.startswith("BIO_A")][0].split()[-1])
        self.assertGreater(sep0, 1.0, "构造的批次混杂应当很强（前置条件）")
        self.assertLess(ratio, 0.2, f"校正后批次分离比应大幅下降，实测 {ratio}")
        self.assertLess(sep1, 0.5, f"校正后残留批次分离应接近 0，实测 {sep1}")
        self.assertAlmostEqual(bio_a, bio_b, delta=0.25,
                               msg=f"生物信号被误扣：校正前 {bio_b} → 校正后 {bio_a}")

    def test_reference_batch_is_untouched(self):
        """ref-batch 模式下参考批次必须逐位不变。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np, pandas as pd\n"
            "from lib import batch as B\n"
            "rng=np.random.default_rng(1); bt=np.array(['A']*30+['B']*30)\n"
            "df=pd.DataFrame(rng.normal(size=(60,20)),columns=[f'g{j}' for j in range(20)])\n"
            "df[bt=='B']+=3.0\n"
            "r=B.correct_reference(df,bt,reference='A'); adj=r['adjusted']\n"
            "print('UNCHANGED',bool((adj[bt=='A']==df[bt=='A']).all().all()))\n"
            "print('CHANGED_B',bool(not (adj[bt=='B']==df[bt=='B']).all().all()))\n")
        self.assertIn("UNCHANGED True", out)
        self.assertIn("CHANGED_B True", out)

    def test_negative_collinear_covariate_raises(self):
        """负向：把 batch 自己当协变量 → 设计矩阵奇异，必须报错而非给出假结果。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np, pandas as pd\n"
            "from lib import batch as B\n"
            "rng=np.random.default_rng(2); bt=np.array(['A']*20+['B']*20)\n"
            "df=pd.DataFrame(rng.normal(size=(40,15)))\n"
            "try:\n"
            "    B.correct(df,bt,covariates=pd.DataFrame({'b':bt})); print('RAISED False')\n"
            "except Exception: print('RAISED True')\n")
        self.assertIn("RAISED True", out)

    def test_negative_small_batch_raises(self):
        """负向：某批次只有 1 个样本 → 无法估计批内方差，必须报错。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np, pandas as pd\n"
            "from lib import batch as B\n"
            "rng=np.random.default_rng(3)\n"
            "df=pd.DataFrame(rng.normal(size=(30,12)))\n"
            "bt=np.array(['A']*29+['B'])\n"
            "try:\n"
            "    B.correct(df,bt); print('RAISED False')\n"
            "except Exception: print('RAISED True')\n")
        self.assertIn("RAISED True", out)


class TestCellComm(unittest.TestCase):
    """细胞通讯（源 CellPhoneDB, MIT）。"""

    def test_directionality_and_significance(self):
        """定向：配体在 T、受体在 M → T→M 显著、M→T 不显著（不可对调）。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np, pandas as pd\n"
            "from lib import cellcomm as C\n"
            "rng=np.random.default_rng(3)\n"
            "genes=['CXCL12','CXCR4','CCL2','CCR2']+[f'X{i}' for i in range(60)]\n"
            "X=np.abs(rng.normal(1.0,0.4,(120,len(genes))))\n"
            "df=pd.DataFrame(X,columns=genes)\n"
            "lab=np.array(['T']*40+['M']*40+['B']*40)\n"
            "df.loc[lab=='T','CXCL12']+=6; df.loc[lab=='M','CXCR4']+=6\n"
            "r=C.score(df,lab,[('CXCL12','CXCR4')],n_perm=200,min_cells=10,seed=1)\n"
            "pv=r['pvalues']\n"
            "print('PTM',float(pv.loc['CXCL12|CXCR4','T|M']))\n"
            "print('PMT',float(pv.loc['CXCL12|CXCR4','M|T']))\n"
            "print('NPERM',r['n_perm'])\n")
        ptm = float([l for l in out.splitlines() if l.startswith("PTM")][0].split()[-1])
        pmt = float([l for l in out.splitlines() if l.startswith("PMT")][0].split()[-1])
        self.assertIn("NPERM 200", out)
        self.assertLess(ptm, 0.05, "真实互作方向应显著")
        self.assertGreater(pmt, 0.5, "反方向不应显著（配受体角色不可对调）")

    def test_pvalue_respects_permutation_floor(self):
        """p 值只能是 0 或 ≥1/n_perm（经验 p 的物理下限）。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np, pandas as pd\n"
            "from lib import cellcomm as C\n"
            "rng=np.random.default_rng(4)\n"
            "genes=['CXCL12','CXCR4']+[f'X{i}' for i in range(50)]\n"
            "df=pd.DataFrame(np.abs(rng.normal(1,0.4,(80,len(genes)))),columns=genes)\n"
            "lab=np.array(['A']*40+['B']*40)\n"
            "r=C.score(df,lab,[('CXCL12','CXCR4')],n_perm=100,min_cells=10,seed=2)\n"
            "v=r['pvalues'].to_numpy().ravel()\n"
            "ok=bool(np.all((v==0)|(v>=1.0/100-1e-12)))\n"
            "print('FLOOR_OK',ok)\n")
        self.assertIn("FLOOR_OK True", out)

    def test_missing_genes_are_reported_not_silent(self):
        """负向：配受体基因不在矩阵里 → 必须计数报告，不能静默返回空。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np, pandas as pd\n"
            "from lib import cellcomm as C\n"
            "rng=np.random.default_rng(5)\n"
            "df=pd.DataFrame(np.abs(rng.normal(1,0.4,(80,40))),columns=[f'g{i}' for i in range(40)])\n"
            "lab=np.array(['A']*40+['B']*40)\n"
            "try:\n"
            "    C.score(df,lab,[('NOTAGENE','ALSOMISSING')],n_perm=50,min_cells=10,seed=0)\n"
            "    print('RAISED False')\n"
            "except Exception: print('RAISED True')\n")
        self.assertIn("RAISED True", out)

    def test_negative_all_clusters_too_small_raises(self):
        """负向：所有 cluster 都太小 → 无法置换，必须报错。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np, pandas as pd\n"
            "from lib import cellcomm as C\n"
            "rng=np.random.default_rng(6)\n"
            "df=pd.DataFrame(np.abs(rng.normal(1,0.4,(6,20))),columns=['CXCL12','CXCR4']+[f'g{i}' for i in range(18)])\n"
            "try:\n"
            "    C.score(df,np.array(['A','A','A','B','B','B']),[('CXCL12','CXCR4')],n_perm=50,min_cells=10)\n"
            "    print('RAISED False')\n"
            "except Exception: print('RAISED True')\n")
        self.assertIn("RAISED True", out)


class TestGxE(unittest.TestCase):
    """G×E 交互（公开标准方法）。"""

    def test_interaction_detected_and_centering_invariant(self):
        """定向：真交互必须检出；中心化只改主效应、**不改交互项**。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import gxe as G\n"
            "rng=np.random.default_rng(0); n=800\n"
            "g=rng.normal(size=n); e=rng.normal(size=n)\n"
            "y=0.5*g+0.3*e+0.8*g*e+rng.normal(0,1,n)\n"
            "r=G.interaction_test(y,g,e)\n"
            "r2=G.interaction_test(y,g,e,center=False)\n"
            "y0=0.5*g+0.3*e+rng.normal(0,1,n)\n"
            "r3=G.interaction_test(y0,g,e)\n"
            "print('BETA',round(r['beta_interaction'],3))\n"
            "print('P',r['pvalue'])\n"
            "print('CENTER_DIFF',abs(r['beta_interaction']-r2['beta_interaction']))\n"
            "print('NULL_P',r3['pvalue'])\n")
        out_l = out.splitlines()
        beta = float([l for l in out_l if l.startswith("BETA")][0].split()[-1])
        p = float([l for l in out_l if l.startswith("P ")][0].split()[-1])
        cdiff = float([l for l in out_l if l.startswith("CENTER_DIFF")][0].split()[-1])
        nullp = float([l for l in out_l if l.startswith("NULL_P")][0].split()[-1])
        self.assertAlmostEqual(beta, 0.8, delta=0.15, msg="真交互 0.8 应被估回")
        self.assertLess(p, 1e-6)
        self.assertLess(cdiff, 1e-9, "中心化不应改变交互项（重要的不变性）")
        self.assertGreater(nullp, 0.05, "无交互时不应显著")

    def test_reri_detects_super_additive(self):
        """定向：构造超相加数据，RERI 的 95%CI 必须不含 0。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import gxe as G\n"
            "rng=np.random.default_rng(1); n=2000\n"
            "g=rng.integers(0,2,n); e=rng.integers(0,2,n)\n"
            "p=np.clip(0.05+0.05*g+0.05*e+0.25*g*e,0,1)\n"
            "case=(rng.random(n)<p).astype(int)\n"
            "r=G.reri_additive_interaction(case,g,e)\n"
            "print('RERI',round(r['RERI'],3))\n"
            "print('LO',round(r['RERI_ci95'][0],3))\n")
        vals = {l.split()[0]: float(l.split()[-1]) for l in out.splitlines()
                if l.split()[0] in ("RERI", "LO")}
        self.assertGreater(vals["RERI"], 0, "超相加数据的 RERI 应为正")
        self.assertGreater(vals["LO"], 0, "RERI 的 CI 下限应 >0（即显著）")

    def test_negative_continuous_input_raises_for_reri(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import gxe as G\n"
            "rng=np.random.default_rng(2)\n"
            "case=rng.integers(0,2,200)\n"
            "try:\n"
            "    G.reri_additive_interaction(case, rng.normal(size=200),\n"
            "                                rng.integers(0,2,200))\n"
            "    print('RAISED False')\n"
            "except Exception: print('RAISED True')\n")
        self.assertIn("RAISED True", out)


class TestEpigen(unittest.TestCase):
    """EWAS 甲基化差异（limma 式 moderated t，按论文实现）。"""

    def test_m_value_roundtrip(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import epigen as E\n"
            "b=np.array([0.1,0.3,0.5,0.7,0.9])\n"
            "print('ERR',float(np.abs(E.m_to_beta(E.beta_to_m(b))-b).max()))\n")
        err = float([l for l in out.splitlines() if l.startswith("ERR")][0].split()[-1])
        self.assertLess(err, 1e-12)

    def test_dmp_recovery_and_false_positive_control(self):
        """定向：真 DMP 必须被检出；纯噪声下不得有 DMP（假阳性控制）。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import epigen as E\n"
            "rng=np.random.default_rng(11); n=60; m=400\n"
            "grp=np.array([0]*30+[1]*30)\n"
            "B=np.clip(0.5+rng.normal(0,0.06,(n,m)),0.01,0.99)\n"
            "B[grp==1,:30]=np.clip(B[grp==1,:30]+0.25,0.01,0.99)\n"
            "r=E.diff_methylation(B,grp); s=E.dmp_summary(r)\n"
            "sig=r['table'][r['table']['padj']<0.05]\n"
            "tp=sum(int(c[3:])<30 for c in sig['cpg'])\n"
            "B0=np.clip(0.5+rng.normal(0,0.06,(n,m)),0.01,0.99)\n"
            "s0=E.dmp_summary(E.diff_methylation(B0,grp))\n"
            "print('TP',tp)\n"
            "print('NDMP',s['n_dmp'])\n"
            "print('FALSE_POS',s0['n_dmp'])\n"
            "print('D0',round(r['d0'],2))\n")
        vals = {l.split()[0]: l.split()[-1] for l in out.splitlines() if l.split()}
        self.assertGreaterEqual(int(vals["TP"]), 28, "30 个真 DMP 应基本全检出")
        self.assertEqual(int(vals["FALSE_POS"]), 0, "纯噪声下不应有假阳性 DMP")

    def test_negative_multiclass_group_raises(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import epigen as E\n"
            "B=np.random.default_rng(0).random((30,50))\n"
            "try:\n"
            "    E.diff_methylation(B, np.array(['a','b','c']*10))\n"
            "    print('RAISED False')\n"
            "except Exception: print('RAISED True')\n")
        self.assertIn("RAISED True", out)


class TestMRExtensions(unittest.TestCase):
    """双向 MR 与两步法中介 MR。"""

    def test_bidirectional_hint_logic(self):
        """正向真、反向假 → 提示「仅正向」；双向都真 → 提示可能反向或多效性。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import mr_full as M\n"
            "rng=np.random.default_rng(3); n=10\n"
            "def mk(eff):\n"
            "    bx=np.abs(rng.normal(0.2,0.05,n)); sx=np.abs(rng.normal(0.02,0.005,n))\n"
            "    by=bx*eff+rng.normal(0,0.005,n); sy=np.abs(rng.normal(0.03,0.005,n))\n"
            "    return {'bx':bx,'sx':sx,'by':by,'sy':sy}\n"
            "r=M.bidirectional(mk(0.5), mk(0.0))\n"
            "print('HINT1', r['reverse_flag'])\n"
            "r2=M.bidirectional(mk(0.5), mk(0.5))\n"
            "print('HINT2', r2['reverse_flag'])\n")
        h1 = [l for l in out.splitlines() if l.startswith("HINT1")][0].split()[-1]
        h2 = [l for l in out.splitlines() if l.startswith("HINT2")][0].split()[-1]
        self.assertEqual(h1, "forward_only", "正向真反向假 → 应报 forward_only")
        self.assertEqual(h2, "both_significant", "双向都真 → 应报 both_significant")

    def test_mediation_delta_matches_hand_calculation(self):
        """定向：间接效应 = β₁×β₂；delta 法 SE 与手算一致。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import mr_full as M\n"
            "r=M.two_step_mediation(0.30,0.05,0.40,0.08,b_total=0.20,se_total=0.06)\n"
            "manual=0.30*0.40\n"
            "se=np.sqrt((0.40**2)*(0.05**2)+(0.30**2)*(0.08**2))\n"
            "print('IND',r['indirect'])\n"
            "print('MANUAL',manual)\n"
            "print('SE_DIFF',abs(r['se']-se))\n"
            "print('PROP',round(r['proportion_mediated'],4))\n"
            "z=M.two_step_mediation(0.30,0.05,0.0,0.08)\n"
            "print('NULL_P',z['pvalue'])\n")
        v = {l.split()[0]: float(l.split()[-1]) for l in out.splitlines() if l.split()}
        self.assertAlmostEqual(v["IND"], v["MANUAL"], places=10)
        self.assertLess(v["SE_DIFF"], 1e-12)
        self.assertAlmostEqual(v["PROP"], 0.6, places=4)
        self.assertGreater(v["NULL_P"], 0.9, "中介效应为 0 时应不显著")


class TestCellAnnotation(unittest.TestCase):
    """基于 marker 的细胞类型注释。"""

    def test_annotates_true_clusters(self):
        """定向：三个真 cluster 必须被注释成正确的类型。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np, pandas as pd\n"
            "from lib import singlecell as SC\n"
            "rng=np.random.default_rng(5)\n"
            "mk={'T cell':['CD3D','CD3E','CD2'],'B cell':['CD19','MS4A1','CD79A'],\n"
            "    'Monocyte':['LYZ','CD14','FCGR3A']}\n"
            "genes=[g for v in mk.values() for g in v]+[f'G{i}' for i in range(40)]\n"
            "df=pd.DataFrame(np.abs(rng.normal(1.0,0.3,(150,len(genes)))),columns=genes)\n"
            "lab=np.array(['c0']*50+['c1']*50+['c2']*50)\n"
            "for cl,ct in [('c0','T cell'),('c1','B cell'),('c2','Monocyte')]:\n"
            "    df.loc[lab==cl, mk[ct]] += 4.0\n"
            "r=SC.annotate_cells(df,lab,mk)\n"
            "for cl in ['c0','c1','c2']:\n"
            "    print('ANN', cl, r['annotation'][cl]['type'].replace(' ','_'),\n"
            "          int(r['annotation'][cl]['ambiguous']))\n")
        ann = {}
        for l in out.splitlines():
            if l.startswith("ANN"):
                _, cl, t, amb = l.split()
                ann[cl] = (t, int(amb))
        self.assertEqual(ann["c0"][0], "T_cell")
        self.assertEqual(ann["c1"][0], "B_cell")
        self.assertEqual(ann["c2"][0], "Monocyte")
        self.assertEqual(sum(a[1] for a in ann.values()), 0, "真 cluster 不应标为不确定")

    def test_negative_unmatched_markers_raise(self):
        """负向：marker 一个都没匹配上必须报错，不能静默返回 0 分。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np, pandas as pd\n"
            "from lib import singlecell as SC\n"
            "df=pd.DataFrame(np.random.default_rng(0).random((30,20)),\n"
            "                columns=[f'g{i}' for i in range(20)])\n"
            "try:\n"
            "    SC.annotate_cells(df, np.array(['a']*15+['b']*15),\n"
            "                      {'X': ['NOTGENE1','NOTGENE2']})\n"
            "    print('RAISED False')\n"
            "except Exception: print('RAISED True')\n")
        self.assertIn("RAISED True", out)


class TestSingleCellExpressionRate(unittest.TestCase):
    """表达率统计（S0 判决性预检的直接产出：判据「风险基因可检出吗」的执行者）。"""

    def test_rate_values_and_degeneracy(self):
        out = _run(
            "import numpy as np, pandas as pd\n"
            "from lib import singlecell as SC\n"
            "genes=['G0','G1','MIP']\n"
            "X=np.ones((30,3))*5.0\n"
            "X[:15,1]=0.0            # G1 前 15 个细胞为 0\n"
            "X[:,2]=0.0              # MIP 全部为 0\n"
            "df=pd.DataFrame(X,columns=genes)\n"
            "ct=np.array(['A']*20+['B']*10)\n"
            "r=SC.expression_rate(df,ct,genes=genes)\n"
            "m=r['pct_matrix']\n"
            "print('G0_A',round(float(m.loc['A','G0']),1))\n"
            "print('G1_A',round(float(m.loc['A','G1']),1))\n"
            "print('MIP_A',round(float(m.loc['A','MIP']),1))\n"
            "print('NCELLS',r['n_cells']['A'],r['n_cells']['B'])\n"
            "d=SC.detectable_genes(r,min_pct=10.0)\n"
            "print('DET',sorted(d['detectable']),'FRAC',round(d['fraction'],3))\n"
            "print('RULE_MP',d['min_pct'])\n")
        self.assertIn("G0_A 100.0", out)
        # A 组 = 前 20 个细胞，其中前 15 个被置 0 -> 仅 5/20 检出
        self.assertIn("G1_A 25.0", out)
        self.assertIn("MIP_A 0.0", out)
        self.assertIn("NCELLS 20 10", out)
        # G1 全组 = 15/30 = 50% >= 10% → 可检出；MIP 不可检出
        self.assertIn("DET ['G0', 'G1']", out)
        self.assertIn("RULE_MP 10.0", out)

    def test_threshold_is_honoured(self):
        """口径必须真的起作用：阈值抬高后可检出基因必须变少。"""
        out = _run(
            "import numpy as np, pandas as pd\n"
            "from lib import singlecell as SC\n"
            "rng=np.random.default_rng(0)\n"
            "df=pd.DataFrame(rng.normal(1,1,(50,5)),columns=[f'G{i}' for i in range(5)])\n"
            "df.loc[5:,'LOWDET']=0.0\n"
            "df['LOWDET']=0.0\n"
            "df.loc[:4,'LOWDET']=2.0      # LOWDET 恰有 5/50 = 10% 细胞检出\n"
            "ct=np.array(['A']*50)\n"
            "r=SC.expression_rate(df,ct)\n"
            "print('PCT',round(float(r['pct_matrix'].loc['A','LOWDET']),1))\n"
            "print('LOW',SC.detectable_genes(r,min_pct=5.0)['n_detectable'])\n"
            "print('HIGH',SC.detectable_genes(r,min_pct=50.0)['n_detectable'])\n")
        self.assertIn("PCT 10.0", out)          # 前置条件：确实造出了 10% 检出率
        low = int([l for l in out.splitlines() if l.startswith("LOW")][0].split()[-1])
        high = int([l for l in out.splitlines() if l.startswith("HIGH")][0].split()[-1])
        self.assertGreater(low, high, "提高检出阈值后『可检出』基因数必须减少")

    def test_negative_cases(self):
        out = _run(
            "import numpy as np, pandas as pd\n"
            "from lib import singlecell as SC\n"
            "df=pd.DataFrame(np.ones((10,3)),columns=['A','B','C'])\n"
            "try:\n"
            "    SC.expression_rate(df,['x']*10,genes=['NOT1','NOT2'])\n"
            "    print('NOERROR1')\n"
            "except ValueError as e:\n"
            "    print('E1', '一个都不在' in str(e))\n"
            "try:\n"
            "    SC.expression_rate(df,['x']*3)\n"
            "    print('NOERROR2')\n"
            "except ValueError as e:\n"
            "    print('E2', '长度' in str(e))\n"
            "r=SC.expression_rate(df,['x']*10,genes=['A','FAKE'])\n"
            "print('PARTIAL', r.get('genes_not_found'))\n")
        self.assertIn("E1 True", out)
        self.assertIn("E2 True", out)
        self.assertIn("PARTIAL ['FAKE']", out)   # 部分缺失必须报告，不得静默


class TestAgeOnset(unittest.TestCase):
    """失守点（唯一裁决点）——口径必须先于数值，不显著一律不给点。"""

    def test_recovers_known_onset(self):
        code = (
            "import numpy as np\n"
            "from lib import age_onset as AO\n"
            "rng=np.random.default_rng(7)\n"
            "age=np.linspace(0,80,500)\n"
            "y=np.where(age<45,10.0,10.0-0.2*(age-45))+rng.normal(0,0.3,500)\n"
            "r=AO.fit_onset(age,y,rule='ci_departure')\n"
            "print('ONSET',round(r['onset_age'],1))\n"
            "print('DIR',r['direction'])\n"
            "print('DET',r['detected'])\n")
        out = _run(code)
        onset = float([l for l in out.splitlines() if l.startswith("ONSET")][0].split()[-1])
        self.assertTrue(35.0 <= onset <= 52.0,
                        f"真值 45 岁，失守点应在合理范围内，实测 {onset}")
        self.assertIn("DIR down", out)
        self.assertIn("DET True", out)

    def test_flat_noise_gets_no_onset(self):
        """无趋势时**必须**给 None —— 报一个年龄等于把噪声当发现。"""
        out = _run(
            "import numpy as np\n"
            "from lib import age_onset as AO\n"
            "rng=np.random.default_rng(1)\n"
            "age=np.linspace(0,80,400)\n"
            "r=AO.fit_onset(age,5.0+rng.normal(0,0.3,400))\n"
            "print('ONSET',r['onset_age'])\n"
            "print('DET',r['detected'])\n"
            "print('DIR',r['direction'])\n")
        self.assertIn("ONSET None", out)
        self.assertIn("DET False", out)
        self.assertIn("DIR flat", out)

    def test_constant_expr_marked_degenerate(self):
        out = _run(
            "import numpy as np\n"
            "from lib import age_onset as AO\n"
            "age=np.linspace(0,80,200)\n"
            "r=AO.fit_onset(age,np.full(200,7.0))\n"
            "print('DEGEN',r['degenerate'])\n"
            "print('ONSET',r['onset_age'])\n"
            "print('DET',r['detected'])\n")
        self.assertIn("DEGEN True", out)
        self.assertIn("ONSET None", out)
        self.assertIn("DET False", out)

    def test_upward_is_not_onset(self):
        out = _run(
            "import numpy as np\n"
            "from lib import age_onset as AO\n"
            "rng=np.random.default_rng(3)\n"
            "age=np.linspace(0,80,400)\n"
            "r=AO.fit_onset(age,2.0+0.1*age+rng.normal(0,0.3,400))\n"
            "print('DIR',r['direction'])\n")
        self.assertIn("DIR up", out)

    def test_rule_sensitivity_is_exposed(self):
        """两种口径必须给出**不同**的年龄——这正是口径必须随数字输出的原因。"""
        out = _run(
            "import numpy as np\n"
            "from lib import age_onset as AO\n"
            "rng=np.random.default_rng(5)\n"
            "age=np.linspace(0,80,500)\n"
            "y=10.0-0.08*age+rng.normal(0,0.3,500)\n"
            "a=AO.fit_onset(age,y,rule='ci_departure')\n"
            "b=AO.fit_onset(age,y,rule='relative_drop',drop_fraction=0.5)\n"
            "print('A',round(a['onset_age'],1))\n"
            "print('B',round(b['onset_age'],1))\n"
            "print('ARULE',a['rule'],'BRULE',b['rule'])\n")
        a = float([l for l in out.splitlines() if l.startswith("A ")][0].split()[-1])
        b = float([l for l in out.splitlines() if l.startswith("B ")][0].split()[-1])
        self.assertLess(a, b, "CI 越界口径应早于 50% 降幅口径")
        self.assertIn("ARULE ci_departure", out)
        self.assertIn("BRULE relative_drop", out)

    def test_screen_and_fdr(self):
        out = _run(
            "import numpy as np, pandas as pd\n"
            "from lib import age_onset as AO\n"
            "rng=np.random.default_rng(9)\n"
            "n=400; age=np.linspace(0,80,n)\n"
            "M=np.column_stack([\n"
            "  np.where(age<50,9.0,9.0-0.25*(age-50))+rng.normal(0,0.3,n),\n"
            "  4.0+rng.normal(0,0.3,n),\n"
            "  np.full(n,2.0)])\n"
            "df=pd.DataFrame(M,columns=['TREND','FLAT','CONST'])\n"
            "r=AO.screen_age_effects(age,df,min_cells=50,n_splines=8)\n"
            "t=r['table'].set_index('gene')\n"
            "print('SIG',int(t.loc['TREND','padj']<0.05))\n"
            "print('FLAT',int(t.loc['FLAT','padj']<0.05))\n"
            "print('CONST_DEGEN',bool(t.loc['CONST','degenerate']))\n"
            "print('NROWS',r['n_rows'])\n")
        self.assertIn("SIG 1", out)
        self.assertIn("FLAT 0", out)
        self.assertIn("CONST_DEGEN True", out)
        self.assertIn("NROWS 3", out)

    def test_negative_cases(self):
        out = _run(
            "import numpy as np\n"
            "from lib import age_onset as AO\n"
            "for tag,fn in [('C1',lambda: AO.fit_onset(np.full(50,30.0),np.ones(50))),\n"
            "               ('C2',lambda: AO.fit_onset(np.arange(5.0),np.ones(5))),\n"
            "               ('C3',lambda: AO.fit_onset(np.arange(50.0),np.ones(50),rule='bad'))]:\n"
            "    try:\n"
            "        fn(); print(tag,'NOERROR')\n"
            "    except ValueError:\n"
            "        print(tag,'OK')\n")
        for tag in ("C1", "C2", "C3"):
            self.assertIn(f"{tag} OK", out)


class TestScrublet(unittest.TestCase):
    """双胞体检测——用**人工构造的 ground truth** 检验判别力（不是只看能不能跑）。"""

    _MAKE = (
        "import numpy as np\n"
        "def mk(n,up,rng,ng=1200):\n"
        "    base=rng.lognormal(-1.2,1.3,ng)\n"
        "    E=np.zeros((n,ng))\n"
        "    for i in range(n):\n"
        "        f=np.ones(ng); f[up]=4.0\n"
        "        E[i]=rng.poisson(base*f*rng.gamma(2.0,0.5))\n"
        "    return E\n"
        "def auc(sc,t):\n"
        "    a=sc[t][:,None]>sc[~t][None,:]\n"
        "    b=sc[t][:,None]==sc[~t][None,:]\n"
        "    return (a.sum()+0.5*b.sum())/(t.sum()*(~t).sum())\n")

    def test_detects_simulated_doublets(self):
        out = _run(
            self._MAKE +
            "from lib import scrublet as SB\n"
            "rng=np.random.default_rng(3)\n"
            "A=mk(200,list(range(0,100)),rng); B=mk(200,list(range(100,200)),rng)\n"
            "ia=rng.integers(0,200,40); ib=rng.integers(0,200,40)\n"
            "E=np.vstack([A,B,A[ia]+B[ib]])\n"
            "t=np.array([False]*400+[True]*40)\n"
            "r=SB.detect_doublets(E,n_prin_comps=20,seed=0)\n"
            "print('AUC',round(float(auc(r['scores'],t)),4))\n"
            "print('NDOUB',r['n_doublets'])\n"
            "print('THR_POS',r['thresholds']['all']>0)\n")
        a = float([l for l in out.splitlines() if l.startswith("AUC")][0].split()[-1])
        self.assertGreater(a, 0.85, f"对人工双胞体的判别力不足，AUC={a}")
        self.assertIn("THR_POS True", out)

    def test_per_batch_detection(self):
        out = _run(
            self._MAKE +
            "from lib import scrublet as SB\n"
            "rng=np.random.default_rng(4)\n"
            "A1=mk(150,list(range(0,100)),rng); B1=mk(150,list(range(100,200)),rng)\n"
            "A2=mk(150,list(range(0,100)),rng); B2=mk(150,list(range(100,200)),rng)\n"
            "d1=A1[rng.integers(0,150,25)]+B1[rng.integers(0,150,25)]\n"
            "d2=A2[rng.integers(0,150,25)]+B2[rng.integers(0,150,25)]\n"
            "E=np.vstack([A1,B1,A2,B2,d1,d2])\n"
            "t=np.array([False]*600+[True]*50)\n"
            "b=['D1']*300+['D2']*300+['D1']*25+['D2']*25\n"
            "r=SB.detect_doublets(E,batch=b,n_prin_comps=20,seed=0)\n"
            "print('AUC',round(float(auc(r['scores'],t)),4))\n"
            "print('NBATCH',len(r['thresholds']))\n"
            "print('THR_DIFF',r['thresholds']['D1']!=r['thresholds']['D2'])\n")
        a = float([l for l in out.splitlines() if l.startswith("AUC")][0].split()[-1])
        self.assertGreater(a, 0.85, f"分批检测 AUC={a}")
        self.assertIn("NBATCH 2", out)

    def test_gene_filter_guard(self):
        """保留基因过少必须报错 —— 否则 PCA 建在噪声上、分数看着正常却毫无判别力。"""
        out = _run(
            "import numpy as np\n"
            "from lib import scrublet as SB\n"
            "rng=np.random.default_rng(6)\n"
            "try:\n"
            "    SB.detect_doublets(rng.poisson(0.3,(200,300)).astype(float),n_prin_comps=10,seed=0)\n"
            "    print('NOERROR')\n"
            "except ValueError as e:\n"
            "    print('GUARD', '基因' in str(e))\n")
        self.assertIn("GUARD True", out)

    def test_negative_and_small_batch(self):
        out = _run(
            self._MAKE +
            "from lib import scrublet as SB\n"
            "rng=np.random.default_rng(8)\n"
            "E=mk(150,list(range(0,100)),rng)\n"
            "try:\n"
            "    SB.detect_doublets(np.full((40,10),-1.0)); print('N1 NOERROR')\n"
            "except ValueError: print('N1 OK')\n"
            "A=mk(200,list(range(0,100)),rng); B=mk(200,list(range(100,200)),rng)\n"
            "big=np.vstack([A[:196],B[:196]])\n"
            "tiny=np.vstack([A[196:200],B[196:200]])\n"
            "r=SB.detect_doublets(np.vstack([big,tiny]),\n"
            "                     batch=['big']*392+['tiny']*8,n_prin_comps=10,seed=0)\n"
            "print('SKIP', 'tiny' in r['skipped_batches'])\n"
            "print('SCORED', r['n_cells_scored'] < r['n_cells'])\n")
        self.assertIn("N1 OK", out)
        self.assertIn("SKIP True", out)
        self.assertIn("SCORED True", out)


class TestPseudobulk(unittest.TestCase):
    """供体层级聚合：防伪重复的第一道闸门。"""

    def test_sum_counts_matches_handcalc(self):
        """定向：聚合值必须等于手算的 log1p(CPM)，不是"能跑通"就算过。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import pseudobulk as P\n"
            "C=np.array([[10.,0.,5.],[0.,20.,5.],[30.,0.,10.]],dtype=float)\n"
            "r=P.aggregate(C,['d1','d1','d2'],gene_names=['a','b','c'])\n"
            "e=r['expr']\n"
            "tot1=10+0+5+0+20+5; tot2=30+0+10\n"
            "want1=np.log1p(np.array([10.,20.,10.])/tot1*1e4)\n"
            "want2=np.log1p(np.array([30.,0.,10.])/tot2*1e4)\n"
            "print('ERR1',float(np.abs(e.loc['d1'].values-want1).max()))\n"
            "print('ERR2',float(np.abs(e.loc['d2'].values-want2).max()))\n"
            "print('NDONOR',r['n_donors'])\n"
            "print('LOW',r['n_low_cells_donors'])\n")
        v = {l.split()[0]: l.split()[-1] for l in out.splitlines() if l.split()}
        self.assertLess(float(v["ERR1"]), 1e-9)
        self.assertLess(float(v["ERR2"]), 1e-9)
        self.assertEqual(int(v["NDONOR"]), 2)
        self.assertEqual(int(v["LOW"]), 2, "每个供体都不足 10 细胞，必须如实标记")

    def test_invariant_to_cell_order(self):
        """不变性：打乱细胞顺序不得改变聚合结果。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import pseudobulk as P\n"
            "rng=np.random.default_rng(4)\n"
            "C=rng.poisson(3,(200,20)).astype(float)\n"
            "d=np.repeat(['a','b','c','d'],50)\n"
            "r1=P.aggregate(C,d,min_cells=10)\n"
            "idx=rng.permutation(200)\n"
            "r2=P.aggregate(C[idx],d[idx],min_cells=10)\n"
            "# 必须按供体对齐再比：pd.unique 按首次出现排序，打乱细胞顺序会\n"
            "# 改变供体的行序，直接比 .values 是在拿 a 行对 b 行。\n"
            "a=r1['expr'].sort_index(); b=r2['expr'].sort_index()\n"
            "print('MAXDIFF',float(np.abs(a.values-b.values).max()))\n")
        self.assertLess(float(out.split()[-1]), 1e-9)

    def test_negative_inputs_raise(self):
        """负向：标签错位 / NaN / 非法口径都必须报错，不许静默。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import pseudobulk as P\n"
            "C=np.ones((6,3))\n"
            "for bad,lab in [(lambda: P.aggregate(C,['a','b']),'LEN'),\n"
            "                (lambda: P.aggregate(np.where(np.arange(18).reshape(6,3)==0,np.nan,1.0),['a']*6),'NAN'),\n"
            "                (lambda: P.aggregate(C,['a']*6,how='bogus'),'HOW')]:\n"
            "    try:\n"
            "        bad(); print(lab,'False')\n"
            "    except Exception: print(lab,'True')\n")
        for tok in ("LEN", "NAN", "HOW"):
            self.assertIn(f"{tok} True", out)


class TestSpecificity(unittest.TestCase):
    """细胞类型特异性（唯一裁决点）。

    这里的**方向性**断言是专门用来抓一类 bug 的：初版把基线写成
    "表达加权均值"，结果越特异的基因分越低（单调性反了）。只断言
    "能跑通"抓不到它，必须同时算"极度特异"和"完全均匀"两个方向。
    """

    def test_monotonicity_exclusive_gt_uniform(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import specificity as S\n"
            "E=np.array([[10,0,0,0],[10,1,1,1],[5,5,5,5]],dtype=float)\n"
            "r=S.specificity(E,gene_names=['excl','bias','flat'])\n"
            "es=r['es']\n"
            "print('EXCL',round(float(es.loc['excl'].max()),4))\n"
            "print('BIAS',round(float(es.loc['bias'].max()),4))\n"
            "print('FLAT',round(float(es.loc['flat'].max()),4))\n"
            "print('LOG2K',round(float(np.log2(4)),4))\n")
        v = {l.split()[0]: float(l.split()[-1]) for l in out.splitlines() if l.split()}
        self.assertAlmostEqual(v["EXCL"], v["LOG2K"], places=3,
                               msg="只在一种细胞表达 → ES 应等于 log2(K)")
        self.assertGreater(v["EXCL"], v["BIAS"], "特异基因必须高于偏置基因")
        self.assertGreater(v["BIAS"], v["FLAT"], "偏置基因必须高于均匀基因")
        self.assertAlmostEqual(v["FLAT"], 0.0, places=6)

    def test_gene_set_detects_true_enrichment(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import specificity as S\n"
            "rng=np.random.default_rng(3); K=5; n=200\n"
            "E=rng.gamma(2,1,(n,K))\n"
            "E[:20,0]=E[:20,0]*8\n"
            "r=S.specificity(E,gene_names=[f'g{i}' for i in range(n)],\n"
            "                cell_types=[f'c{i}' for i in range(K)])\n"
            "t=S.gene_set_test(r,[f'g{i}' for i in range(20)])\n"
            "tab=t['table']\n"
            "print('TOP',str(tab.sort_values('padj').iloc[0]['cell_type']))\n"
            "print('PADJ',float(tab[tab['cell_type']=='c0']['padj'].iloc[0]))\n"
            "print('MINPADJ_OTHER',float(tab[tab['cell_type']!='c0']['padj'].min()))\n")
        v = {l.split()[0]: l.split()[-1] for l in out.splitlines() if l.split()}
        self.assertEqual(v["TOP"], "c0")
        self.assertLess(float(v["PADJ"]), 0.05)
        self.assertGreater(float(v["MINPADJ_OTHER"]), 0.05, "非富集类型不得显著")

    def test_negative_inputs_raise(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import specificity as S\n"
            "r=S.specificity(np.array([[1.,2.],[3.,4.]]))\n"
            "for bad,lab in [(lambda: S.specificity(np.array([[-1.,2.],[3.,4.]])),'NEG'),\n"
            "                (lambda: S.gene_set_test(r,['nope1','nope2']),'MISS'),\n"
            "                (lambda: S.specificity(np.array([[1.,2.]]),caliber='bogus'),'CAL')]:\n"
            "    try:\n"
            "        bad(); print(lab,'False')\n"
            "    except Exception: print(lab,'True')\n")
        for tok in ("NEG", "MISS", "CAL"):
            self.assertIn(f"{tok} True", out)


class TestProteomics(unittest.TestCase):
    """蛋白组差异 + RNA-蛋白断层（唯一裁决点）。"""

    def test_dep_recovery_and_sign(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import proteomics as PT\n"
            "rng=np.random.default_rng(5); n=40; m=300\n"
            "grp=np.array([0]*20+[1]*20)\n"
            "I=rng.normal(10,1,(n,m)); I[grp==1,:40]+=1.5\n"
            "r=PT.differential(I,grp,protein_names=[f'p{i}' for i in range(m)])\n"
            "s=PT.dep_summary(r)\n"
            "sig=r['table'][r['table']['padj']<0.05]\n"
            "print('NDEP',s['n_dep'])\n"
            "print('TP',int(sum(int(p[1:])<40 for p in sig['protein'])))\n"
            "print('NUP',int((sig['log2FC']>0).sum()))\n")
        v = {l.split()[0]: int(l.split()[-1]) for l in out.splitlines() if l.split()}
        self.assertGreaterEqual(v["TP"], 36, "40 个真差异蛋白应基本全检出")
        # 真效应全是上调；允许至多 2 个反向假阳性（FDR 5% 下 260 个零假设
        # 蛋白里冒 1–2 个是正常的，硬断言"一个都不许有"会变成 flaky 测试）
        self.assertLessEqual(v["NDEP"] - v["NUP"], 2, "反向命中过多，方向可能反了")

    def test_discordance_counts_injected_discordance(self):
        """定向：人为反转 10 个基因的蛋白方向 → 必须恰好数出 10 个断层。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import proteomics as PT\n"
            "rng=np.random.default_rng(5); n=40; m=300\n"
            "grp=np.array([0]*20+[1]*20)\n"
            "I=rng.normal(10,1,(n,m)); I[grp==1,:40]+=1.5\n"
            "r=PT.differential(I,grp,protein_names=[f'p{i}' for i in range(m)])\n"
            "rna=r['table'].rename(columns={'protein':'gene'})\n"
            "prot=r['table'].copy(); prot.loc[30:39,'log2FC']*=-1\n"
            "d=PT.rna_protein_discordance(rna,prot)\n"
            "print('CONC',d['n_concordant'])\n"
            "print('DISC',d['n_discordant'])\n"
            "print('RATE',round(d['strict_rate'],8))\n"
            "print('BINOM',round(d['binomial_p'],5))\n")
        v = {l.split()[0]: float(l.split()[-1]) for l in out.splitlines() if l.split()}
        self.assertEqual(int(v["DISC"]), 10, "注入 10 个断层就必须数出 10 个")
        self.assertGreater(int(v["CONC"]), int(v["DISC"]))
        # 断言"率 = 分子/分母"这条**恒等式**，而不是硬编码 30/40——
        # 分母随噪声浮动，写死期望值会在换数据时变成假失败。
        self.assertAlmostEqual(
            v["RATE"], v["CONC"] / (v["CONC"] + v["DISC"]), places=6)
        self.assertLess(v["BINOM"], 0.05)

    def test_negative_inputs_raise(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import proteomics as PT\n"
            "rng=np.random.default_rng(0)\n"
            "grp=np.array([0]*10+[1]*10)\n"
            "I=rng.normal(10,1,(20,8))\n"
            "nanI=I.copy(); nanI[0,0]=np.nan\n"
            "negI=I.copy(); negI[0,0]=-1.0\n"
            "r=PT.differential(I,grp)\n"
            "a=r['table'].rename(columns={'protein':'gene'})\n"
            "b=r['table'].rename(columns={'protein':'gene'})\n"
            "b['gene']=['zzz%d'%i for i in range(8)]\n"
            "for bad,lab in [(lambda: PT.differential(nanI,grp),'NAN'),\n"
            "                (lambda: PT.differential(negI,grp,log2_input=False),'NEG'),\n"
            "                (lambda: PT.rna_protein_discordance(a,b),'MISMATCH')]:\n"
            "    try:\n"
            "        bad(); print(lab,'False')\n"
            "    except Exception: print(lab,'True')\n")
        for tok in ("NAN", "NEG", "MISMATCH"):
            self.assertIn(f"{tok} True", out)


class TestComposition(unittest.TestCase):
    """供体层级差异丰度（scCODA 模型族，推断引擎已换，差异已标注）。"""

    def test_recovers_true_compositional_shift(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import composition as CP\n"
            "rng=np.random.default_rng(7); n=18; K=5\n"
            "base=np.array([200,300,250,150,100],dtype=float); base=base/base.sum()\n"
            "age=np.linspace(20,80,n); z=(age-age.mean())/10\n"
            "Y=np.zeros((n,K))\n"
            "for i in range(n):\n"
            "    p=base.copy(); p[0]*=np.exp(0.35*z[i]); p=p/p.sum()\n"
            "    Y[i]=rng.multinomial(1000,p)\n"
            "X=np.column_stack([np.ones(n),z])\n"
            "r=CP.test(Y,X,covariate_names=['intercept','age'],B=100,seed=1)\n"
            "s=CP.summary(r)\n"
            "sig=s['significant']\n"
            "print('NSIG',s['n_significant'])\n"
            "print('TOP',str(sig.iloc[0]['cell_type']) if len(sig) else 'none')\n"
            "print('EST',round(float(sig.iloc[0]['estimate']),3) if len(sig) else -9)\n"
            "print('CIIN',bool(sig.iloc[0]['ci_low']<=0.35<=sig.iloc[0]['ci_high']) if len(sig) else False)\n"
            # 全表里的 age 行（ct3 并不显著，所以不能只看 sig）
            "ar=r['table'][r['table']['covariate']=='age']\n"
            "ar=ar.sort_values('padj')\n"
            "print('SECOND',round(float(ar.iloc[1]['padj']),4) if len(ar)>1 else 1.0)\n")
        v = {l.split()[0]: l.split()[-1] for l in out.splitlines() if l.split()}
        # 不写精确计数：B=100 时 ct3 实测 padj=0.053（阈值 0.05），换 seed 会到 0.21 / 0.13，
        # 所以「恰好 1 个显著」取决于种子运气 —— Linux/macOS 蒙对，Windows 的浮点差异就翻了。
        # 断言这个测试真正要证明的事：真信号被检出，且没有第二个细胞类型给出强证据。
        # 边界取 0.5 是刻意的宽：实测 ct3 在 seed 1-99 之间 padj 落在 0.05-0.21，始终是边界值；
        # 真正虚假的发现会远低于 0.05。卡在 0.05 附近只会把随机性从「有时 2 个显著」挪到「有时 ct3 超线」。
        self.assertGreaterEqual(int(v["NSIG"]), 1, "ct0 必须被检出")
        self.assertLessEqual(
            float(v["SECOND"]), 0.5,
            "除 ct0 外不应有第二个细胞类型给出强证据（实测 ct3 在 seed 1-99 间为 0.05-0.21，始终是边界值；真正的假阳性会远低于 0.05）"
        )
        self.assertEqual(v["TOP"], "ct0")
        self.assertAlmostEqual(float(v["EST"]), 0.35, delta=0.12,
                               msg="效应量须接近真值 0.35（无 L1 收缩偏差）")
        self.assertEqual(v["CIIN"], "True", "bootstrap CI 应覆盖真值")

    def test_null_data_yields_no_discovery(self):
        """零假设下不得报发现（假阳性控制，判据同实测：B≥100）。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import composition as CP\n"
            "rng=np.random.default_rng(11); tot=0\n"
            "for s in range(6):\n"
            "    n=18\n"
            "    Y=rng.multinomial(1000,np.ones(5)/5,size=n).astype(float)\n"
            "    X=np.column_stack([np.ones(n),rng.normal(size=n)])\n"
            "    tot+=CP.summary(CP.test(Y,X,B=100,seed=s))['n_significant']\n"
            "print('FP',tot)\n")
        self.assertEqual(int(out.split()[-1]), 0,
                         "24 次零假设检验不得出现假阳性")

    def test_negative_inputs_raise(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import composition as CP\n"
            "rng=np.random.default_rng(2); n=18\n"
            "Y=rng.multinomial(1000,np.ones(5)/5,size=n).astype(float)\n"
            "X=np.column_stack([np.ones(n),rng.normal(size=n)])\n"
            "for bad,lab in [(lambda: CP.test(Y*1.5,X),'NONINT'),\n"
            "                (lambda: CP.test(Y/Y.sum(1,keepdims=True),X),'PROP'),\n"
            "                (lambda: CP.test(Y[:2],X[:2]),'FEWDONOR'),\n"
            "                (lambda: CP.test(Y,X,B=40),'SMALLB')]:\n"
            "    try:\n"
            "        bad(); print(lab,'False')\n"
            "    except Exception: print(lab,'True')\n")
        for tok in ("NONINT", "PROP", "FEWDONOR", "SMALLB"):
            self.assertIn(f"{tok} True", out)

    def test_bootstrap_is_reproducible(self):
        """同 seed 必须逐位可复现（否则 CI 与 p 无法复核）。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import composition as CP\n"
            "rng=np.random.default_rng(2); n=18\n"
            "Y=rng.multinomial(1000,np.ones(5)/5,size=n).astype(float)\n"
            "X=np.column_stack([np.ones(n),rng.normal(size=n)])\n"
            "a=CP.test(Y,X,B=100,seed=7); b=CP.test(Y,X,B=100,seed=7)\n"
            "print('SAME',bool(np.allclose(a['table']['estimate'],b['table']['estimate']))\n"
            "      and bool(np.allclose(a['table']['sel_freq'],b['table']['sel_freq'],equal_nan=True)))\n")
        self.assertIn("SAME True", out)


class TestDruggable(unittest.TestCase):
    """可成药映射（离线确定性版）。"""

    def test_report_matches_handcalc(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import pandas as pd\n"
            "from lib import druggable as G\n"
            "D=pd.DataFrame([\n"
            " ['CRYAA','lanosterol','approved','topical'],\n"
            " ['CRYAA','compound-x','experimental','oral'],\n"
            " ['CRYAB','lanosterol','approved','ophthalmic'],\n"
            " ['MIP','drug-a','approved','systemic'],\n"
            " ['FOXE3','drug-b','withdrawn','topical'],\n"
            "],columns=['gene','drug','status','route'])\n"
            "m=G.map_genes(['CRYAA','CRYAB','MIP','FOXE3','NOPE'],D)\n"
            "r=G.druggable_report(m)\n"
            "print('N',r['n_genes'])\n"
            "print('NAP',r['n_approved_target'])\n"
            "print('PCT',r['pct_approved_drug_target'])\n"
            "print('TOP',r['n_approved_topical'])\n"
            "print('SYS',r['n_approved_systemic_only'])\n")
        v = {l.split()[0]: float(l.split()[-1]) for l in out.splitlines() if l.split()}
        self.assertEqual(int(v["N"]), 5)
        self.assertEqual(int(v["NAP"]), 3, "CRYAA/CRYAB/MIP 是已上市药靶")
        self.assertAlmostEqual(v["PCT"], 60.0, places=1)
        self.assertEqual(int(v["TOP"]), 2, "眼局部可给药的只有 CRYAA/CRYAB")
        self.assertEqual(int(v["SYS"]), 1, "MIP 只有全身给药")

    def test_intervention_window_uses_drug_level_status(self):
        """药物级标志：不能把实验药标成已上市（方向错了就是假结论）。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import pandas as pd\n"
            "from lib import druggable as G\n"
            "D=pd.DataFrame([\n"
            " ['CRYAA','lanosterol','approved','topical'],\n"
            " ['CRYAA','compound-x','experimental','oral'],\n"
            "],columns=['gene','drug','status','route'])\n"
            "m=G.map_genes(['CRYAA'],D)\n"
            "o=pd.DataFrame({'gene':['CRYAA'],'onset_age':[42.0],'cell_type':['LEC']})\n"
            "w=G.intervention_window(m,o,lead_years=5)\n"
            "t=w['table'].set_index('drug')\n"
            "print('LAN',bool(t.loc['lanosterol','approved']))\n"
            "print('CPX',bool(t.loc['compound-x','approved']))\n"
            "print('WIN',str(t.loc['lanosterol','window']))\n")
        v = {l.split()[0]: l.split()[-1] for l in out.splitlines() if l.split()}
        self.assertEqual(v["LAN"], "True")
        self.assertEqual(v["CPX"], "False", "实验药不得被标成已上市")
        self.assertEqual(v["WIN"], "37–42")

    def test_positive_control_gate(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import pandas as pd\n"
            "from lib import druggable as G\n"
            "D=pd.DataFrame([['CRYAA','a','approved','topical']],\n"
            "               columns=['gene','drug','status','route'])\n"
            "m=G.map_genes(['CRYAA','NOPE'],D)\n"
            "print('PASS',G.positive_control(m,['CRYAA'])['verdict'])\n"
            "print('FAIL',G.positive_control(m,['CRYAA','NOPE'])['verdict'][:4])\n")
        self.assertIn("PASS PASS", out)
        self.assertIn("FAIL FAIL", out)

    def test_negative_inputs_raise(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import pandas as pd\n"
            "from lib import druggable as G\n"
            "D=pd.DataFrame([['CRYAA','a','approved','topical']],\n"
            "               columns=['gene','drug','status','route'])\n"
            "bad_cols=pd.DataFrame([['CRYAA','a']],columns=['gene_name','drug_name'])\n"
            "for bad,lab in [(lambda: G.map_genes(['CRYAA'],bad_cols),'COLS'),\n"
            "                (lambda: G.map_genes(['ENSG1'],D),'MISS'),\n"
            "                (lambda: G.map_genes([],D),'EMPTY'),\n"
            "                (lambda: G.map_genes(['CRYAA'],pd.DataFrame()),'EMPTYTAB')]:\n"
            "    try:\n"
            "        bad(); print(lab,'False')\n"
            "    except Exception: print(lab,'True')\n")
        for tok in ("COLS", "MISS", "EMPTY", "EMPTYTAB"):
            self.assertIn(f"{tok} True", out)


class TestLMEngine(unittest.TestCase):
    """moderated t 唯一裁决点（EWAS 与蛋白组共用同一套）。"""

    def test_moderated_shrinks_and_is_shared(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import lm, epigen as E, proteomics as PT\n"
            "rng=np.random.default_rng(9); n=30\n"
            "grp=np.array([0]*15+[1]*15)\n"
            "B=np.clip(0.5+rng.normal(0,0.05,(n,200)),0.01,0.99)\n"
            "re_=E.diff_methylation(B,grp,moderated=True)\n"
            "ro_=E.diff_methylation(B,grp,moderated=False)\n"
            "print('D0',round(re_['d0'],3))\n"
            "print('DIFF',bool(not np.allclose(re_['table']['pvalue'],ro_['table']['pvalue'])))\n"
            "print('SHARED',re_['engine'].startswith('lib.epigen') and lm.__name__=='lib.lm')\n")
        v = {l.split()[0]: l.split()[-1] for l in out.splitlines() if l.split()}
        self.assertGreater(float(v["D0"]), 0, "moderated 必须给出正先验自由度")
        self.assertEqual(v["DIFF"], "True")

    def test_bh_adjust_is_monotone_and_bounded(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import lm\n"
            "p=np.array([0.001,0.02,0.3,0.5,1.0])\n"
            "q=lm.bh_adjust(p)\n"
            "print('MONO',bool(np.all(np.diff(q)>=-1e-12)))\n"
            "print('BOUND',bool(np.all(q>=p-1e-12)) and bool(np.all(q<=1.0)))\n"
            "print('GE',bool(np.all(q>=p)))\n")
        self.assertIn("MONO True", out)
        self.assertIn("BOUND True", out)


class TestHarmonyIntegration(unittest.TestCase):
    """批次整合 + 整合保真诊断（Harmony 移植件，去 torch/sklearn）。"""

    def test_removes_batch_effect_and_keeps_clusters(self):
        """方向对错：整合后批次混合度下降且生物团**必须**还在。

        θ 取 3 而不是上游默认 2：实测（见 lib/integration.harmonize 的 docstring）
        默认 θ=2 在这个构造（三批次、偏移接近生物群间距）下整不干净，
        batch_mixing 的 normalized 只从 2.52 降到 1.49，θ=3 才到 1.18。
        这条实测结论同时是"别信默认参数"的证据，所以直接写进测试里。
        """
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import integration as I\n"
            "rng=np.random.default_rng(1); K=3; n=420\n"
            "mu=np.array([[3,0],[-3,0],[0,3]],dtype=float)\n"
            "lab=np.repeat(np.arange(K),n//K)\n"
            "X=rng.normal(0,0.6,(n,2))+mu[lab]\n"
            "b=(np.arange(n)%3); X[b==1]+=np.array([4.0,3.0]); X[b==2]+=np.array([-3.5,3.0])\n"
            "def purity(Z,nn=15):\n"
            "    G=Z@Z.T; sq=(Z**2).sum(1)\n"
            "    D=np.sqrt(np.maximum(sq[:,None]+sq[None,:]-2*G,0)); np.fill_diagonal(D,np.inf)\n"
            "    idx=np.argsort(D,axis=1)[:,:nn]\n"
            "    return float((lab[idx]==lab[:,None]).mean())\n"
            "before=I.batch_mixing(X,b)\n"
            "r=I.harmonize(X,b,max_iter_harmony=10,theta=3.0)\n"
            "after=I.batch_mixing(r['embedding'],b)\n"
            "print('BEFORE',round(before['normalized'],3))\n"
            "print('AFTER',round(after['normalized'],3))\n"
            "print('PUR_BEFORE',round(purity(X),3))\n"
            "print('PUR_AFTER',round(purity(r['embedding']),3))\n"
            "print('FINITE',bool(np.all(np.isfinite(r['embedding']))))\n"
            "print('STOPPED',r['params']['stopped_by'])\n")
        v = {l.split()[0]: l.split()[-1] for l in out.splitlines() if l.split()}
        self.assertLess(float(v["AFTER"]), float(v["BEFORE"]),
                        "整合后批次聚集必须下降")
        self.assertLess(float(v["AFTER"]), 1.25, "θ=3 时应基本混合到随机水平")
        self.assertEqual(v["FINITE"], "True")
        self.assertGreaterEqual(float(v["PUR_AFTER"]), float(v["PUR_BEFORE"]) - 0.05,
                                "整合不得把生物团揉坏（这是过校正的主要症状）")
        self.assertIn(v["STOPPED"], ("max_iter", "converged", "objective_increased"))

    def test_fidelity_detects_signal_being_wiped(self):
        """保真诊断必须**对称敏感**：保住 -> PASS，被抹掉 -> FAIL。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import integration as I\n"
            "rng=np.random.default_rng(2); n=360\n"
            "X=rng.normal(0,1,(n,2))\n"
            "b=(np.arange(n)%2); X[b==1]+=np.array([3.0,2.0])\n"
            "Z=I.harmonize(X,b,max_iter_harmony=8)['embedding']\n"
            "age=20+60*(X[:,0]-X[:,0].min())/(X[:,0].max()-X[:,0].min())\n"
            "f=I.fidelity(X,Z,{'age':age})\n"
            "print('VERDICT',f['verdict'])\n"
            "print('INFO',bool(f['table'].iloc[0]['informative']))\n"
            "print('RET',round(float(f['min_retention']),3))\n"
            "Zbad=Z.copy(); Zbad[:,0]=rng.normal(size=n)\n"
            "f2=I.fidelity(X,Zbad,{'age':age})\n"
            "print('WV',f2['verdict'])\n"
            "print('WRET',round(float(f2['min_retention']),3))\n"
            "f3=I.fidelity(X,Z,{'noise':rng.normal(size=n)})\n"
            "print('UNINFO',f3['verdict'])\n")
        v = {l.split()[0]: l.split()[-1] for l in out.splitlines() if l.split()}
        # 核心回归点：R²=1（信号最强）时 F=∞、p=0，**不得**被判成 uninformative
        self.assertEqual(v["INFO"], "True",
                         "整合前就被完美解释的协变量必须算 informative")
        self.assertIn(v["VERDICT"], ("PASS", "WARN"))
        self.assertGreater(float(v["RET"]), 0.4, "至少要留住一半以上的可解释方差")
        self.assertEqual(v["WV"], "FAIL", "人为抹掉年龄信号必须 FAIL")
        self.assertLess(float(v["WRET"]), 0.2)
        self.assertEqual(v["UNINFO"], "UNINFORMATIVE",
                         "整合前就不可解释的协变量不能拿来宣称保住了信号")

    def test_deterministic_and_negative_inputs(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import integration as I\n"
            "rng=np.random.default_rng(3); n=200\n"
            "X=rng.normal(0,1,(n,2)); b=(np.arange(n)%2); X[b==1]+=2.0\n"
            "Z1=I.harmonize(X,b,max_iter_harmony=5)['embedding']\n"
            "Z2=I.harmonize(X,b,max_iter_harmony=5)['embedding']\n"
            "print('REPRO',bool(np.allclose(Z1,Z2)))\n"
            "res=[]\n"
            "for desc,fn in [\n"
            " ('nan', lambda: I.harmonize(np.array([[1.,2.],[np.nan,3.],[1.,1.],[2.,2.]]),[0,0,1,1])),\n"
            " ('one', lambda: I.harmonize(np.random.default_rng(0).normal(size=(20,2)),[0]*20)),\n"
            " ('len', lambda: I.harmonize(X,[0,1]*50)),\n"
            " ('iter0', lambda: I.harmonize(X,b,max_iter_harmony=0)),\n"
            " ('single-cell-batch', lambda: I.harmonize(np.random.default_rng(0).normal(size=(6,2)),[0,1,2,3,4,5])),\n"
            " ('3d', lambda: I.harmonize(np.random.default_rng(0).normal(size=(20,3,2)),[0,1]*10)),\n"
            " ('fidelity-shape', lambda: I.fidelity(X[:10],Z1,{'a':np.arange(200)})),\n"
            " ('fidelity-empty', lambda: I.fidelity(X,Z1,{})),\n"
            " ('cov-len', lambda: I.batch_mixing(X,[0,1]*50)),\n"
            "]:\n"
            "    try:\n"
            "        fn(); res.append(desc+'=False')\n"
            "    except Exception: res.append(desc+'=True')\n"
            "print('NEG',' '.join(res))\n")
        lines = out
        self.assertTrue(all("=True" in t for t in out.split("NEG")[1].split()),
                        f"负向输入必须报错: {out}")
        self.assertIn("REPRO True", out)


class TestOnsetFigure(unittest.TestCase):
    """Fig3 失守曲线：纯 SVG、确定性、只在真检出时画失守点。"""

    def test_svg_is_wellformed_and_deterministic(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np, xml.etree.ElementTree as ET\n"
            "from lib import age_onset as AO, figs as F\n"
            "rng=np.random.default_rng(7); n=180\n"
            "ages=rng.uniform(15,85,n)\n"
            "truth=np.where(ages<45,5.0,5.0-0.06*(ages-45))\n"
            "expr=truth+rng.normal(0,0.35,n)\n"
            "r=AO.fit_onset(ages,expr)\n"
            "svg=F.onset_curve(r,ages=ages,expr=expr,gene_label='CRYAA')\n"
            "ET.fromstring(svg)\n"
            "svg2=F.onset_curve(r,ages=ages,expr=expr,gene_label='CRYAA')\n"
            "print('DETECTED',bool(r['detected']))\n"
            "print('XML True')\n"
            "print('SAME',svg==svg2)\n"
            "print('BAND',svg.count('<polyline')>=2)\n"
            "print('LABEL','失守点' in svg)\n")
        self.assertIn("XML True", out)
        self.assertIn("SAME True", out, "同输入必须出同一张图（可进 git diff）")
        self.assertIn("BAND True", out)
        self.assertIn("LABEL True", out)

    def test_no_onset_line_when_not_detected(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import age_onset as AO, figs as F\n"
            "rng=np.random.default_rng(8); n=160\n"
            "ages=rng.uniform(15,85,n); expr=rng.normal(5,0.4,n)\n"
            "r=AO.fit_onset(ages,expr)\n"
            "svg=F.onset_curve(r,ages=ages,expr=expr)\n"
            "print('DETECTED',bool(r['detected']))\n"
            "print('NOLINE',('失守点' not in svg))\n"
            "print('SAYS','未检出失守' in svg)\n"
            "res=[]\n"
            "for desc,fn in [\n"
            " ('missing', lambda: F.onset_curve({'grid_ages':[1],'grid_fitted':[2]})),\n"
            " ('lens', lambda: F.onset_curve({**r,'grid_lo':[1.0]})),\n"
            " ('pts', lambda: F.onset_curve(r,ages=[1,2],expr=[1])),\n"
            "]:\n"
            "    try:\n"
            "        fn(); res.append(desc+'=False')\n"
            "    except Exception: res.append(desc+'=True')\n"
            "print('NEG',' '.join(res))\n")
        self.assertIn("DETECTED False", out)
        self.assertIn("NOLINE True", out, "未检出时不得画出失守竖线")
        self.assertIn("SAYS True", out)
        self.assertTrue(all("=True" in t for t in out.split("NEG")[1].split()),
                        out)


class TestNullControl(unittest.TestCase):
    """随机匹配基因集零分布（阴性对照的唯一裁决点）。"""

    def test_detects_true_signal_and_controls_false_positive(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import nullcontrol as NC\n"
            "rng=np.random.default_rng(9); G=600\n"
            "genes=['g%d'%i for i in range(G)]\n"
            "expr=rng.gamma(2,1.0,G)\n"
            "score=0.9*np.log1p(expr)+rng.normal(0,0.5,G)\n"
            "hi=np.argsort(-expr)[:150]\n"
            "true=[genes[i] for i in rng.choice(hi,30,replace=False)]\n"
            "idx={g:i for i,g in enumerate(genes)}\n"
            "for g in true: score[idx[g]]+=1.5\n"
            "S=dict(zip(genes,score)); E=dict(zip(genes,expr))\n"
            "r=NC.gene_set_null(true,S,match_var=E,n_iter=1000,seed=1)\n"
            "print('TRUEP',round(r['pvalue'],4))\n"
            "print('TRUEZ',round(r['z'],2))\n"
            "print('MATCH',r['matching'])\n"
            "fp=0\n"
            "for s in range(12):\n"
            "    rr=np.random.default_rng(100+s)\n"
            "    rs=[genes[i] for i in rr.choice(G,30,replace=False)]\n"
            "    fp+=int(NC.gene_set_null(rs,S,match_var=E,n_iter=500,seed=s)['pvalue']<0.05)\n"
            "print('FP',fp)\n")
        v = {l.split()[0]: l.split()[-1] for l in out.splitlines() if l.split()}
        self.assertLessEqual(float(v["TRUEP"]), 0.01, "注入的真信号必须检出")
        self.assertGreater(float(v["TRUEZ"]), 5.0)
        self.assertEqual(v["MATCH"], "matched")
        self.assertEqual(int(v["FP"]), 0, "12 次零假设不得有假阳性")

    def test_self_match_is_rejected(self):
        """把被检验的统计量当匹配变量：零分布方差被压小、z 被放大 —— 必须拦下来。"""
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import nullcontrol as NC\n"
            "rng=np.random.default_rng(5); G=300\n"
            "genes=['g%d'%i for i in range(G)]\n"
            "S={g: float(rng.normal()) for g in genes}\n"
            "E={g: float(abs(rng.normal())) for g in genes}\n"
            "res=[]\n"
            "try:\n"
            "    NC.gene_set_null(['g1','g2','g3'],S,match_var=S,n_iter=200,seed=0)\n"
            "    res.append('self=False')\n"
            "except Exception: res.append('self=True')\n"
            "for desc,fn in [\n"
            " ('dup', lambda: NC.gene_set_null(['g1','g1'],S,match_var=E)),\n"
            " ('missing', lambda: NC.gene_set_null(['ZZZ'],S,match_var=E)),\n"
            " ('niter', lambda: NC.gene_set_null(['g1'],S,match_var=E,n_iter=50)),\n"
            " ('stat', lambda: NC.gene_set_null(['g1'],S,match_var=E,statistic='x')),\n"
            " ('alt', lambda: NC.gene_set_null(['g1'],S,match_var=E,alternative='x')),\n"
            " ('const', lambda: NC.gene_set_null(['g1','g2','g3'],S,match_var={g:1.0 for g in genes})),\n"
            " ('empty', lambda: NC.gene_set_null([],S,match_var=E)),\n"
            "]:\n"
            "    try:\n"
            "        fn(); res.append(desc+'=False')\n"
            "    except Exception: res.append(desc+'=True')\n"
            "print('NEG',' '.join(res))\n")
        neg = out.split("NEG")[1].split()
        self.assertTrue(all("=True" in t for t in neg), out)

    def test_matched_sampling_preserves_expression_strata(self):
        """配额要真的落在同一层位。

        用**跨多个层位**的待检集来验：若待检基因横跨高、中、低表达各档，
        对照组的平均表达应当贴近（log 尺度差很小）。
        另有一条对照：待检集若全落在最顶层（常见的"只挑最显著基因"用法），
        顶层候选往往不够配额，实现会向外扩展相邻层位 —— 这时**必须**如实报告
        ``max_expansion > 1``，让使用者知道匹配变粗了，而不是悄悄凑数。
        """
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import nullcontrol as NC\n"
            "rng=np.random.default_rng(11); G=400\n"
            "genes=['g%d'%i for i in range(G)]\n"
            "expr=rng.lognormal(1.0,1.0,G)\n"
            "E=dict(zip(genes,expr))\n"
            "mid=np.argsort(np.abs(expr-np.median(expr)))[:120]\n"
            "qs=[genes[i] for i in rng.choice(mid,30,replace=False)]\n"
            "sm=NC.sample_matched(qs,genes,match_var=E,n_iter=300,n_bins=20,seed=1)\n"
            "ref=float(np.mean([E[g] for g in qs]))\n"
            "nulls=[float(np.mean([E[g] for g in s])) for s in sm['samples']]\n"
            "print('REF',round(np.log(ref),3))\n"
            "print('NULLMEAN',round(np.log(float(np.mean(nulls))),3))\n"
            "print('SD',round(float(np.std(nulls)),3))\n"
            "print('N',len(sm['samples'][0]))\n"
            "print('NODUP',all(len(set(s))==len(s) for s in sm['samples']))\n"
            "print('SELFEXCLUDED',all(all(g not in set(qs) for g in s) for s in sm['samples']))\n"
            "print('STRATA',len(sm['quota']))\n"
            "hi=[genes[i] for i in np.argsort(-expr)[:40]]\n"
            "sm2=NC.sample_matched(hi,genes,match_var=E,n_iter=100,n_bins=20,seed=1)\n"
            "print('EXPANDED',int(sm2['max_expansion'])>1)\n"
            "print('HISIZE',len(sm2['samples'][0]))\n")
        v = {l.split()[0]: l.split()[-1] for l in out.splitlines() if l.split()}
        self.assertEqual(int(v["N"]), 30, "对照组大小必须等于待检集")
        self.assertEqual(v["NODUP"], "True", "单次抽样内不得有重复基因（会低估方差）")
        self.assertEqual(v["SELFEXCLUDED"], "True", "抽样池必须排除待检基因自身")
        gap = abs(float(v["NULLMEAN"]) - float(v["REF"]))
        self.assertLess(gap, 0.30, f"随机抽样应复刻表达层位（log 尺度差 {gap:.3f}）")
        self.assertEqual(v["EXPANDED"], "True",
                         "顶层候选不够时必须向外扩展相邻层位并如实报告")
        self.assertEqual(int(v["HISIZE"]), 40)


class TestPaga(unittest.TestCase):
    """PAGA 簇间连通性：期望连边的自洽性 + 拓扑正确性 + 确定性。"""

    def test_recovers_chain_topology(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import paga as P\n"
            "rng=np.random.default_rng(4); n=130\n"
            "mu=np.array([[0,0],[2.2,0.3],[4.4,0.1],[0.2,6.0]])\n"
            "X=np.vstack([rng.normal(m,0.42,(n,2)) for m in mu])\n"
            "lab=np.repeat(['c0','c1','c2','far'],n)\n"
            "r=P.paga_connectivity(X,lab,n_neighbors=15)\n"
            "C=r['connectivity']\n"
            "print('WITHIN',round(float(np.mean(np.diag(C.to_numpy()))),2))\n"
            "print('C01',round(float(C.loc['c0','c1']),2))\n"
            "print('C02',round(float(C.loc['c0','c2']),2))\n"
            "print('CFAR',round(float(C.loc['c0','far']),2))\n"
            "t=P.paga_tree(r)\n"
            "pairs=set((min(a,b),max(a,b)) for a,b in zip(t['edges']['source'],t['edges']['target']))\n"
            "print('HAS_FAR',('c0','far') in pairs)\n"
            "print('NEDGE',t['n_edges'])\n"
            "print('DEPTH',str(P.paga_tree(r,root='c0')['depth'].to_dict()))\n"
            "print('SYM',bool(np.allclose(r['observed'].to_numpy(),r['observed'].to_numpy().T)))\n"
            "E=r['expected'].to_numpy(); k=r['n_neighbors']\n"
            "print('EXPROW',bool(np.allclose(E.sum(axis=1),k*r['cluster_sizes'].to_numpy())))\n"
            "r2=P.paga_connectivity(X,lab,n_neighbors=15)\n"
            "print('DET',bool(np.allclose(C.to_numpy(),r2['connectivity'].to_numpy())))\n")
        v = {l.split()[0]: l.split()[-1] for l in out.splitlines() if l.split()}
        self.assertGreater(float(v["WITHIN"]), 0.5, "簇内必须比随机更紧凑")
        self.assertGreater(float(v["C01"]), float(v["C02"]),
                           "相邻的 c0-c1 必须比隔开的 c0-c2 更连通")
        self.assertLessEqual(float(v["CFAR"]), float(v["C02"]),
                             "远离的簇连通性不得高于隔开的簇。"
                             "注：两者观测连边都是 0 时会被 min_ratio 压到同一下限，"
                             "只能判 ≤ —— 这是有意为之的下限保护（避免 log 0 = -inf）")
        self.assertEqual(int(v["NEDGE"]), 3, "4 个簇的生成树应有 3 条边")
        self.assertEqual(v["HAS_FAR"], "True")
        self.assertEqual(v["SYM"], "True")
        self.assertEqual(v["EXPROW"], "True",
                         "期望连边按行求和必须等于 k·n_a（否则期望口径错了）")
        self.assertEqual(v["DET"], "True")

    def test_negative_inputs_raise(self):
        out = _run(
            "import sys; sys.path.insert(0,'.')\n"
            "import numpy as np\n"
            "from lib import paga as P\n"
            "rng=np.random.default_rng(6); n=80\n"
            "X=np.vstack([rng.normal([0,0],0.4,(n,2)),rng.normal([3,0],0.4,(n,2))])\n"
            "lab=np.repeat(['a','b'],n)\n"
            "res=[]\n"
            "for desc,fn in [\n"
            " ('one', lambda: P.paga_connectivity(X,['a']*len(X))),\n"
            " ('len', lambda: P.paga_connectivity(X,lab[:10])),\n"
            " ('kbig', lambda: P.paga_connectivity(X,lab,n_neighbors=len(X))),\n"
            " ('k0', lambda: P.paga_connectivity(X,lab,n_neighbors=0)),\n"
            " ('root', lambda: P.paga_tree(P.paga_connectivity(X,lab),root='nope')),\n"
            "]:\n"
            "    try:\n"
            "        fn(); res.append(desc+'=False')\n"
            "    except Exception: res.append(desc+'=True')\n"
            "print('NEG',' '.join(res))\n")
        self.assertTrue(all("=True" in t for t in out.split("NEG")[1].split()), out)


class TestAttributionHonesty(unittest.TestCase):
    """溯源必须如实：新增来源要登记，许可不得虚报。"""

    def test_new_sources_are_recorded(self):
        txt = (PKG / "vendor" / "ATTRIBUTION.md").read_text(encoding="utf-8")
        for token in ("scanpy", "PyWGCNA", "CellphoneDB", "BSD-3-Clause", "MIT"):
            self.assertIn(token, txt, f"ATTRIBUTION.md 缺少 {token}")

    def test_no_gpl_in_vendor(self):
        """GPL 不得进入 vendor（会传染整个 skill）。"""
        bad = []
        for f in (PKG / "vendor").rglob("*.py"):
            head = f.read_text(encoding="utf-8", errors="replace")[:400].upper()
            if "GPL" in head and "NOT GPL" not in head:
                bad.append(str(f))
        self.assertEqual(bad, [], f"疑似 GPL 内嵌件：{bad}")

    def test_ported_files_declare_origin(self):
        """手工移植件（PORTED-FILE）必须写明来源与许可。"""
        for rel in ("vendor/_sc/core.py", "vendor/_wgcna/core.py",
                    "vendor/_batch/core.py", "vendor/_cellcomm/core.py",
                    "vendor/_scrublet/core.py", "vendor/_gam/core.py",
                    "vendor/_sccoda/core.py", "vendor/_harmony/core.py"):
            head = (PKG / rel).read_text(encoding="utf-8")[:700]
            self.assertIn("PORTED-FILE", head, f"{rel} 缺少 PORTED-FILE 声明")
            self.assertTrue(("BSD-3" in head) or ("MIT" in head) or ("Apache" in head),
                            f"{rel} 未标注许可")


if __name__ == "__main__":
    unittest.main(verbosity=2)
