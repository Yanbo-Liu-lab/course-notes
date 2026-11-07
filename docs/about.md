# 关于

这个站点用来放我大三专业课的知识点总结，目前收录：

- **弹性力学**：吴家龙《弹性力学》（第 3 版）第 1–7 章

内容依据教材整理，属于个人复习笔记，不是教材替代品；公式、符号与结论以教材为准。教材原文与扫描件不公开。

## 制作方法

笔记的提示词、各章大纲、生成脚本和 Word/PDF 排版流水线都在同一个仓库里：

- [course-notes（Gitee）](https://gitee.com/the-fifth-seaso/course-notes)
- 方法说明：仓库中的 `方法与工具/制作流程.md`
- 提示词：`方法与工具/prompts/`
- 站点配置：仓库根目录的 `mkdocs.yml`

换一门课时，复制 `方法与工具/configs/elasticity.json`，为每章单独写大纲，再跑生成与排版脚本即可。

## 技术栈

- 站点：[MkDocs](https://www.mkdocs.org/) + [Material for MkDocs](https://squidfunk.github.io/mkdocs-material/)
- 公式：MathJax 3
- 笔记源文件：Markdown + LaTeX
- PDF：pandoc + XeLaTeX；Word：pandoc（原生 OMML 公式）
