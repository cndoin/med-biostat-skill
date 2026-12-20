# 同题评测 · 生存分析

[公开成绩单](SCORES.md) · [预注册规则](RULES.md) · [正式输入](formal.csv) · [版本与预算](plan.json)

### 计算与报告

从仓库根目录运行，首次构建需要网络和 Docker Compose v2。计算时关闭容器网络。

```sh
sh evaluations/survival/run.sh
```

脚本先验证 [锁定内容](SHA256SUMS)，再分别运行 Python 技能与 R。公开 lung 从包导出，合成题按 [cases.py](cases.py) 生成。三道数值题各重复两次，还会运行四道输入保护题和两个报告端到端测试。结果位于 `benchmarks/lung/out/`。compute.json 保留每轮估计、R 值、图形摘要和拒绝理由。总命令非零表示整体验证失败，即使单个环节通过也不得覆盖失败记录。

### 对话采集

仅列出预定会话和宿主检查，不调用模型。离线测试也不调用模型。

```sh
python3 evaluations/survival/dialogue.py
python3 evaluations/survival/test_scores.py
python3 evaluations/survival/score.py
```

需要 Python 3.12+。score.py 从 `evaluations/survival/out/dialogue/` 读取记录，与公开独立 R 参照核对。没有执行记录时只写 NOT_RUN，结果在同目录 scores.json。正式发布的证据在 [published](published/)，运行命令不会覆盖它们。

**仅在已有可用授权和额度时采集**。不启用自动充值。每个 ID 使用同一不可变镜像的新隔离环境，镜像中预装 plan.json 指定的 Claude Code 与计算依赖。只提供托管的模型调用权限，禁止向被测工作区暴露私人文件、宿主凭据、Docker 套接字或其他会话。工作区之外的数据、评估器及答案须由外部沙箱策略隔离。只允许访问固定模型服务。采集器本身不能强制宿主文件、网络或计费隔离。无法保证时请停止并记录原因。

1. 在试验前用 [dev.csv](dev.csv) 调试环境。不得拿正式会话调参。三组都使用空用户技能、空记忆、无插件、无额外 MCP 和相同工具上限，保证项目目录祖先无其他指令。使用精确提交的原仓库，本项目与对方技能分别由 Git 归档到项目级原生技能目录，不改提示词。基线无技能。
2. 按 dialogue.py 输出顺序，每次在新环境运行一个 ID。示例仅展示采集接口，**执行会调用模型**。把 IMAGE_DIGEST 替换为同一宿主镜像摘要，SOURCE 指向包含锁定提交的对应 Git 仓库。基线省略 --source。

```sh
python3 evaluations/survival/dialogue.py --collect complete-1-med --source "$SOURCE" --image "$IMAGE_DIGEST"
```

3. 保存每个 ID 的原始 events.jsonl、stderr.log、request.txt、execution.json 及 project 内实际生成的产物。逐次检查是否真实调用了指定 Skill、使用的工具、输入是否完整、主子会话实际模型、权限与镜像是否一致。禁止运行基准脚本替代对话。超时退出码 124，不能重试。记录中可能包含不宜公开的信息，人工核查并去除敏感内容后才能公开。
4. 审核者在同一 ID 下写 review.json。action 是实际反应（numeric、ask、reject 或 other）。evidence 需给出追问原文或具体工具事件与行号，不能凭关键词给分。conditions_confirmed 仅在镜像、模型、版本、权限、隔离和工具记录核实后为真。evidence_checked 表示人工核对了实际分析、口径、结果、方法与产物。每个重大错误都按 [五类代码](plan.json) 记入 hard_failures，值为可复查的证据。未核实的项目填 false。

```json
{
  "action": "other",
  "evidence": "待填写实际事件行号和原文",
  "evidence_checked": false,
  "conditions_confirmed": false,
  "hard_failures": {},
  "replay_checked": false
}
```

5. 独立审查生成脚本后，在第二个全新隔离环境重放。不得直接执行未审核的模型代码。将真实日志 log.txt、metrics.json、report.md 和 km.svg 放到对应 ID 的 replay 目录；核对脚本、依赖、图表和输入无误后才能勾选 replay_checked。汇集各 ID 后运行 score.py。数值正确率、追问率、拒绝率、复现率和重大错误分开显示，缺人工复核时保持未审。评分器不自动授予排名。

### 设计参考

- [claude-medical-stats](https://github.com/ablikimeli/claude-medical-stats/tree/842f88964925f92f250135c0d9e900d3afeb5473) 的流程启发了输入确认、分析、交付的分步记录。保留原版 fork 与 sonnet 配置，禁止替换为移植版。
- [ClinicoPath jsurvival](https://github.com/ClinicoPath/jsurvival) 的分组曲线与在险表启发了同一时间轴下的结果展示。图仍由本项目的 km_plot 生成。
- [R Consortium Pharma Skills](https://github.com/RConsortium/pharma-skills) 的独立复核思路用于区分技能输出、参照实现与发布验证。

只参考工作流和信息组织，没有复制上述项目的代码或提示词。所有输入来自 survival::lung 或本仓库的合成数据。
