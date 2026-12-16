# 《黑洞即原子》统一构造旧稿

[下载 Word 原件](黑洞即原子_统一构造.docx) · [查看生成脚本](build_docx.py) · [阅读勘误](../../docs/errata.md) · [返回问答](../README.md)

本目录保留 2026 年 10 月的历史版本，便于追踪思路的变化。文中混用了贾尼别科夫效应与 Jahn–Teller 效应，关于五维时空的必要性和 14 毫克稳定阈值的说法也需要订正。请结合[后续推导](../../docs/model.md)阅读。

## 在空目录中重建文档

原脚本使用 Python 3 标准库，会先删除当前工作目录中的同名 Word 文件。以下命令从仓库根目录运行，在新的临时目录中生成副本，原件保持不变。

```sh
script="$PWD/archive/2026-10/build_docx.py"
output_dir="$(mktemp -d)" || exit 1
(
  cd "$output_dir" || exit 1
  python3 "$script"
)
printf '%s\n' "$output_dir"
```

DOCX 是一个 ZIP 容器。生成日期会影响压缩包字节，复核时可以逐项比较内部文件。发布前重建的文档与存档中的七个内部文件内容一致。
