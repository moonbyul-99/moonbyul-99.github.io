# 未使用的图片

2026-12-11 整理 `img/` 根目录时归档到这里：把 55 张根目录图片逐个在全仓库
（`.html` / `.md` / `.yml` / `.css` / `.js` / `.py` / `feed.xml` 等，不含 `.git` 与生成的 `preview/out`）
核对了一遍引用，下面这 50 张没有任何地方引用，统一移入本目录，共约 4.9 MB。

这些大多是旧版 Hux / Bootstrap 主题留下的头图（`home-bg-*`、`post-bg-*`、`tag-bg-*`）
和作者素材（`avatar*`、`about-BY-gentle.jpg`、`BY_bolg_logo.png`、`readme-*.png`），
当前版式已不再使用题图。

## 恢复或删除

```powershell
# 需要某张时移回 img/ 根目录
git mv img/_unused/post-bg-desk.jpg img/post-bg-desk.jpg

# 确认整目录都不需要了
git rm -r img/_unused
```

目录名以 `_` 开头，Jekyll 构建时会跳过，不会复制进 `_site`，也不会被 GitHub Pages 发布。

## 仍留在 img/ 根目录的 5 张

| 文件 | 引用位置 |
| --- | --- |
| `404-bg.jpg` | `offline.html` 的 `header-img` |
| `post-bg-desk.jpg` | `_config.yml` 的 `header-img`（同时作为 `og:image`） |
| `sunrui_ai.jpg` | `about.html` 的头像 |
| `favicon.ico` | `_includes/head.html` |
| `apple-touch-icon.png` | `_includes/head.html` |
