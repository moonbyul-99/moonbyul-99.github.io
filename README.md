# RuiRui Blog

我的个人博客：<https://moonbyul-99.github.io/>

黑白排版风格，分成「技术博客」和「个人感想」两个栏目。

## 目录结构

| 路径 | 作用 |
| --- | --- |
| `_posts/` | 文章，文件名为 `YYYY-MM-DD-短名.md` |
| `tech.html` | 技术博客列表（`/tech/`） |
| `reflections.html` | 个人感想列表（`/reflections/`） |
| `tags.html` | 标签索引（`/tags/`） |
| `about.html` | 关于页（`/about/`） |
| `_layouts/`、`_includes/` | Jekyll 模板 |
| `css/site.css` | 全站样式 |
| `js/site.js`、`js/math.js` | 目录与阅读位置、代码语言标签、KaTeX 公式渲染 |
| `assets/katex/` | 自托管 KaTeX（不依赖外部 CDN） |
| `preview/` | 本地预览工具，不参与线上构建 |

## 写一篇新文章

1. 把 `preview/templates/post.md` 复制到 `_posts/YYYY-MM-DD-名字.md`。
2. front matter 里的 `section` 必须写：`section: tech` 或 `section: notes`
   （`notes` 会出现在「个人感想」，其余出现在「技术博客」）。
3. `tags` 只用于展示和标签页，不决定分区。
4. 本地预览：双击 `preview\start.cmd`，或依次执行
   `python preview\build.py`、`python preview\serve.py`，然后打开
   <http://127.0.0.1:8020/preview/out/index.html>。
5. 提交并推送后，GitHub Pages 会用 Jekyll 自动构建。

草稿写 `published: false`，不会出现在任何列表里。

## 写作约定

- 正文用标准 Markdown；`##` / `###` 会自动生成文章页左侧目录。
- 公式：`$...$` 行内、`$$...$$` 行间，浏览器端用自托管 KaTeX 渲染。
- 代码块在开头三个反引号后写语言名（`python`、`r`、`bash`…），会带语言标签和配色。
- 图片放在 `img/YYYYMMDD/`，用站点绝对路径引用；不要写内联样式，主题会统一处理。
- 题图用 front matter 的 `header-img`；省略则不显示题图。

## 致谢

1. 最初的模板 fork 自 [Hux](https://github.com/Huxpro/huxpro.github.io)，并参考了
   [Bai Ying](https://github.com/qiubaiying) 的版本。
2. 感谢 Jekyll、GitHub Pages。
3. 2026 年视觉与结构重做：黑白排版、技术 / 感想分区、KaTeX 自托管。

## License

遵循 MIT 许可证。有关详细，请参阅 [LICENSE](LICENSE)。
