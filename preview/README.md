# 版式预览（本地）

这是博客改版的设计预览，**不会改动正式站点**的任何文件。

预览页由 `build.py` 从 `_posts/`、`about.html`、`_config.yml` 读取内容生成，
公式使用本机 R 自带的 KaTeX 0.15.3 预渲染（不依赖网络）。

## 打开预览

双击 `preview\start.cmd`，或在仓库根目录执行：

```powershell
python preview\build.py      # 生成静态页面到 preview\out\
python preview\serve.py      # 启动本地服务器并打开浏览器
```

默认地址：<http://127.0.0.1:8020/preview/out/index.html>

- 首页：栏目入口（技术博客 / 个人感想）+ 最近更新
- 技术博客：<http://127.0.0.1:8020/preview/out/tech.html>
- 个人感想：<http://127.0.0.1:8020/preview/out/reflections.html>
- 深色模式跟随系统；也可以在链接后加 `?theme=dark` 强制查看。
- 设计说明与审阅要点：`/preview/out/design.html`

## 栏目规则

- 线上站点以文章 front matter 的 `section:` 为准：`tech` 进「技术博客」，`notes` 进「个人感想」；
- 预览脚本额外提供兜底：没有写 `section` 时，带 `碎碎念 / 随笔 / 感想 / 个人感想 / 生活 / 日记` 任一标签的文章归入个人感想；
- 新文章请按模板写 `section`。

## 如何写一篇新文章

1. 在 `_posts/` 新建文件，文件名必须是 `YYYY-MM-DD-英文或拼音短名.md`，例如
   `_posts/2026-12-11-some-notes.md`。
2. 从 `preview/templates/post.md` 复制 front matter 和结构，改成自己的内容。
3. 正文按标准 Markdown 写，具体约定见模板里的注释和 `preview/out/design.html`。
4. 保存后运行 `preview\start.cmd`（或在仓库根目录依次执行
   `python preview\build.py`、`python preview\serve.py`），刷新浏览器检查：
   - 首页「最近更新」里有没有这篇、栏目标签对不对；
   - 技术博客 / 个人感想列表里有没有；
   - 文章页的目录、公式、代码配色、图片是否正常；
   - 手机宽度（浏览器窗口拉窄）下是否正常。
5. 确认后 `git add _posts/...`、`git commit`、`git push` 即可发布。

`published: false` 的文章不会出现在预览和 Jekyll 构建里，可以用来存草稿。

## 目录

| 路径 | 作用 |
| --- | --- |
| `build.py` | 读取仓库内容，生成预览页 |
| `serve.py` | 以仓库根目录为站点根启动本地服务器 |
| `katex-render.mjs` | 用本地 KaTeX 批量渲染公式 |
| `theme/style.css` | 新主题的全部样式 |
| `theme/app.js` | 文章页目录高亮、预览用主题参数 |
| `theme/vendor/katex/` | 构建时从本机复制，已加入 .gitignore |
| `templates/post.md` | 新文章模板，复制后改内容即可 |
| `out/` | 生成的预览页，已加入 .gitignore |

## 环境

- Python 3.10+，需要 `markdown`、`pyyaml`、`beautifulsoup4`、`pygments`
- Node.js（调用本地 KaTeX）
- 本机 KaTeX 路径：`D:\anaconda\envs\seurat_env\lib\R\doc\html\katex`，
  可用环境变量 `KATEX_SRC` 指向其他副本
