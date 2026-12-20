# Release 草稿 · 可核验的生存分析报告

**状态：候选草稿。** 未合并、未打标签、未发布，未改安装入口或版本号。

[看一份带逐项证据的报告](../benchmarks/lung/example/report.md) · [计算和对话成绩单](../evaluations/survival/SCORES.md) · [预注册规则](../evaluations/survival/RULES.md)

本候选版聚焦一个问题：读者能否从报告中的数字追溯到输入、计算和独立参照。示例使用 R survival 3.8-6 的公开 lung 数据。点击分组人数、在险人数、生存率、HR 或区间端点，可以查看原始精度、数据校验值、实际纳入人数、公式、独立 R 结果、容差和复跑命令。

## 验证范围

3 道数值题各重复两次，均通过独立 R 核对。4 道输入保护题通过。缺事件编码时只留下追问。对缺编码和 PH 分歧分别执行了端到端测试，保留了 [首轮失败与修复](../evaluations/survival/SCORES.md#已公开的失败与修复)。

公开数据中，技能端的残差秩相关和 R 端的得分检验给出不同信号。数值复现通过，仍不能判定比例风险假设成立。示例仅用于统计方法展示。

## 重跑

在分支仓库根目录运行，需支持 Linux 容器的 Docker Compose v2。

```sh
sh evaluations/survival/run.sh
```

[依赖锁定](../benchmarks/lung/requirements.txt) · [实际版本与运行结果](../benchmarks/lung/example/results.json) · [构建镜像](../benchmarks/lung/Dockerfile) · [已验证的 Docker 任务](https://github.com/cndoin/med-biostat-skill/actions/runs/50576185342/job/156058988632)

## 尚未验证

当前环境没有共同宿主 Claude Code。无技能、本技能及原版 claude-medical-stats 三组共 36 次正式对话均未运行。没有对话准确率、追问率、重大错误数或复现率可供比较。没有跨产品领先结论。

[设计来源和复核边界](../evaluations/survival/README.md#设计参考) · 本次仅借鉴工作流，没有引入对照项目代码。
