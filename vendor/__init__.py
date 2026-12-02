"""vendor —— 内嵌工具层（Tier 1）。

设计原则
--------
1. **单一来源**：本目录下所有文件由 `tools/vendor_sync.py` 从上游同步生成，
   带 `# VENDORED-FILE` 头，**不要直接编辑**（改源文件后重跑同步脚本）。
2. **优雅降级**：Tier 1 需要 numpy / pandas / scipy；缺失时本包**不报错**，
   而是把对应能力标记为不可用（`capabilities()`），Tier 0（scripts/，纯标准库）照常工作。
3. **唯一裁决点**：与上游重复的能力只在此保留一份，避免同一逻辑多处实现。

能力分层
--------
* Tier 0（`scripts/`，纯标准库）：取回/核验/质控/位点计数/互证/报告门禁 —— 永远可用。
* Tier 1（本目录，需 numpy/pandas/scipy）：
  - `core.stats`      多重检验 / 效应量 / 缺失 / bootstrap / 假设检验
  - `engines.clinical`  基线表 Table 1 / 两组比较 / 风险表
  - `engines.survival`  KM / log-rank / Cox / 比例风险检验
  - `engines.differential` 差异表达 + 超几何富集
  - `engines.ptm`      翻译后修饰占位率 / 局部 FDR
  - `engines.modeling` 自实现建模（无 sklearn）+ 校准 + 决策曲线
  - `engines.mr_coloc` 孟德尔随机化 + 简化共定位
  - `viz.svg_charts`   纯 SVG 图表（无 matplotlib）
* 零依赖子模块（即使无 numpy 也可用）：
  - `registry`  函数注册表（中英文检索 + 前置校验，纯标准库）
  - `spec`      TRIPOD+AI / STROBE 报告规范对表
"""

from __future__ import annotations

from pathlib import Path

__version__ = "1.0.0"

_HERE = Path(__file__).resolve().parent

# ---- 依赖探测（用内嵌的 _deps，缺依赖不抛错）----
try:
    from . import _deps as _d
    HAS_NUMPY = _d.has("numpy")
    HAS_PANDAS = _d.has("pandas")
    HAS_SCIPY = _d.has("scipy")
except Exception:  # pragma: no cover - 极端情况
    HAS_NUMPY = HAS_PANDAS = HAS_SCIPY = False

# Tier 1 科学栈就绪 = numpy + pandas + scipy。
#
# 为什么 scipy 是**必需**而不是「增强」：8 个 Tier1 引擎里 7 个在模块顶层
# `from scipy import stats`（survival 另需 statsmodels 的 PHReg，且是函数内
# 惰性导入）。旧口径只查 numpy+pandas，于是在「有 numpy/pandas、无 scipy」
# 的解释器里 tier1_sci_stack_ready=True —— 但下面整块 import 必然失败，
# 结果 **所有** 8 个模块被报成不可用，连只依赖 numpy 的 svg_charts 也被连坐。
# 门禁声明「齐备」而探测结果「全不可用」，这两件事同时为真就说明口径本身错了。
SCI_STACK_READY = bool(HAS_NUMPY and HAS_PANDAS and HAS_SCIPY)

# 真实导入成功的模块名集合（由下方条件导出填充）。
# capabilities() 逐模块查它，而不是用 SCI_STACK_READY 一刀切。
_IMPORTED: set = set()

# 零依赖子模块（总是可用）
from . import registry as registry          # noqa: E402,F401
from . import spec as spec                  # noqa: E402,F401

# 条件导出：Tier 1 引擎（缺依赖时保持 None，由调用方查 capabilities()）
stats = clinical = survival = differential = ptm = modeling = mr_coloc = svg_charts = None

if SCI_STACK_READY:
    # 逐模块独立 import，而不是一个 try 包住全部。
    #
    # 为什么必须拆开：任何一个引擎导入失败都会让**整块**失败，于是「A 缺依赖」
    # 被报成「8 个全不可用」。svg_charts 只依赖 numpy，却因为 modeling 需要
    # scipy 而被连坐报成不可用 —— 这正是本包注释里说的「能力误报」。
    # 拆分后每个模块的可用性只由它自己的依赖决定，import_error 记录逐模块失败。
    _IMPORT_ERRORS: dict = {}

    def _load_engine(name: str, importer) -> None:
        """导入一个引擎；失败只记录到 _IMPORT_ERRORS，不影响其余模块。"""
        try:
            mod = importer()
        except Exception as _e:  # noqa: BLE001
            _IMPORT_ERRORS[name] = repr(_e)
            return
        globals()[name] = mod
        _IMPORTED.add(name)

    # core：stats 是其余引擎的公共基础，缺它则下游模块自然导入失败并被逐个记录
    _load_engine("stats", lambda: __import__(f"{__name__}.core.stats", fromlist=["stats"]))
    for _n in ("contract", "audit"):
        try:
            __import__(f"{__name__}.core.{_n}", fromlist=[_n])
        except Exception as _e:  # noqa: BLE001
            _IMPORT_ERRORS[_n] = repr(_e)

    _load_engine("clinical", lambda: __import__(f"{__name__}.engines.clinical", fromlist=["clinical"]))
    _load_engine("survival", lambda: __import__(f"{__name__}.engines.survival", fromlist=["survival"]))
    _load_engine("differential", lambda: __import__(f"{__name__}.engines.differential", fromlist=["differential"]))
    _load_engine("ptm", lambda: __import__(f"{__name__}.engines.ptm", fromlist=["ptm"]))
    _load_engine("modeling", lambda: __import__(f"{__name__}.engines.modeling", fromlist=["modeling"]))
    _load_engine("mr_coloc", lambda: __import__(f"{__name__}.engines.mr_coloc", fromlist=["mr_coloc"]))
    _load_engine("svg_charts", lambda: __import__(f"{__name__}.viz.svg_charts", fromlist=["svg_charts"]))
else:
    # 科学栈未就绪：所有 Tier1 模块保持 None，capabilities() 逐项报 False。
    # 不抛错 —— Tier 0 必须照常可用。
    _IMPORT_ERRORS = {}


def capabilities() -> dict:
    """报告内嵌层的能力就绪度，供 scripts/capabilities.py 与文档使用。"""
    return {
        "version": __version__,
        "tier0_stdlib": True,
        "tier1_sci_stack_ready": SCI_STACK_READY,
        "deps": {"numpy": HAS_NUMPY, "pandas": HAS_PANDAS, "scipy": HAS_SCIPY},
        "zero_dep_modules": ["registry", "spec"],
        "tier1_modules": {
            # 逐模块**真实导入探测**，而不是靠 SCI_STACK_READY 一刀切。
            # 原写法 bool((name in ("stats",)) and SCI_STACK_READY) 恒只报
            # stats 一项：科学栈齐备时其余 7 个模块其实也全部可用，
            # 报告却说不可用 —— 能力误报会让人以为功能缺失而重复造轮子。
            name: (name in _IMPORTED)
            for name in ["stats", "clinical", "survival", "differential",
                         "ptm", "modeling", "mr_coloc", "svg_charts"]
        },
        "import_error": (_IMPORT_ERRORS.get(sorted(_IMPORT_ERRORS)[0])
                         if _IMPORT_ERRORS else None),
        "import_errors": dict(_IMPORT_ERRORS),
        "install_hint": "pip install -r vendor/requirements.txt",
    }
