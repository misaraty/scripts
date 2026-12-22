# Loveit Lite

面向中文博客的 Hugo 站点骨架。首页只显示头像，点击进入按年份排列的文章列表。支持分类、标签、目录、浅色与深色主题、代码高亮及复制、Pagefind 全文搜索。项目根目录包含构建程序和部署配置，建议使用完整仓库。

## 快速开始

使用 Hugo Extended 0.72.0 和 Node.js 24。确认 `hugo version` 包含 `extended`。在含有 `config.toml` 的目录运行以下命令。

```sh
npm ci
npm run build
```

输出目录为 `public/`。每次构建都会清理旧输出，请把原始文件保存在 `content/` 或 `static/`。首次安装依赖需要联网。已安装 Python 3 且命令名为 `python` 时可用 `npm run preview` 构建并预览。Linux 也可以在构建后执行以下命令。

```sh
python3 -m http.server 1414 --bind 127.0.0.1 --directory public
```

打开 [本地预览](http://127.0.0.1:1414/)。修改内容后重新构建并刷新。单独运行 `hugo server` 可预览基本布局，完整的搜索、公式、正文图标和分数须通过 `npm run build` 生成。

## 配置与迁移

所有站点信息集中在根目录的 `config.toml`。

| 用途 | 配置 |
| --- | --- |
| 正式域名 | `baseURL`，含协议及结尾斜线 |
| 站点名、导航栏标题、徽章提示 | `title` |
| 署名、作者链接 | `[author]` 下的 `name`、`link` |
| 简介与关键词 | `[params]` 下的 `description`、`keywords` |
| 头像、浏览器图标、分享图 | `[params]` 下的 `avatar`、`favicon`、`images` |
| 页脚起始年、初始配色 | `since`、`defaultTheme`，配色取 `light`、`dark` 或 `auto` |
| 菜单名称、地址与顺序 | 各 `[[menu.main]]` 的 `name`、`url`、`weight` |
| 每页文章数 | 顶层 `paginate`，默认 50 |
| 搜索结果条数、摘要长度 | `[params.search]` 下的 `maxResultLength`、`snippetLength` |
| 代码复制与折叠 | `[params.page.code]` 下的 `copy`、`maxShownLines`，设为 -1 始终展开 |

将自己的头像放到 `static/images/avatar.png`，并将 `avatar` 改为 `"/images/avatar.png"`。浏览器图标和分享图可分别使用 `"/favicon.ico"` 与 `["/logo.png"]`，文件放在 `static/`。可选的 `appleTouchIcon` 和 `manifest` 也放在 `[params]` 下。默认共用通用图标 `static/mark.svg`。

迁移时在新目录操作，保留原站备份。复制自己的文章目录和文中引用的本地图片、附件。沿用本项目的配置、布局和构建文件。旧的主题目录、站点级布局覆盖、旧索引及缓存无需复制。作者和首页链接由配置生成，正文中手写的域名仍由作者自行维护。

## 写作

发布包的 `content/` 为空。Git 不跟踪空目录，克隆后先运行一次 `npm run build`，程序会创建空目录，再用以下命令创建文章。

```sh
hugo new posts/first.md
```

编辑生成的 Markdown，把 `draft` 改为 `false` 并填写发布时间。支持 `content/posts/文章名/index.zh-cn.md` 和 `content/文章名/index.zh-cn.md`。同一文章只放一处。文章地址沿用文件名或页面包名称，迁移时保留大小写和目录名。未指定日期的独立页不进入归档。

关于页使用 `content/about/index.zh-cn.md`，也可沿用 `content/posts/about/index.zh-cn.md`。存在该页时显示菜单。带日期的关于页默认参与归档，添加 `special: true` 可改用独立页样式并退出归档。单页可设置 `toc: false`、`math: false` 或 `hiddenFromSearch: true`。排除搜索的页面仍然公开。

保留 `version`、`admonition`、`image`、`link`、`style`、`typeit` 和 `bilibili` 短代码。支持 Markdown 图片、图注、表格、脚注、任务列表、注音和分数。支持行内 `$...$`、独立 `$$...$$` 以及化学式 `$\ce{H2O}$`。反斜线和下划线受 Markdown 转义规则影响，复杂表达式请检查构建后的页面。使用 KaTeX 在构建期输出 MathML，浏览器使用本机数学字体。不同系统的数学字形及间距可能有差异。代码块不执行公式和图标替换。

## 部署与维护

Vercel 的根目录指向本项目，选择 Hugo，Node.js 使用 24.x。安装命令 `npm ci`，构建命令 `npm run build`，输出目录 `public`。仓库中提供了 `vercel.json`。如项目控制台曾手动覆盖构建命令或 Hugo 版本，请同步调整。正式域名使用根路径。预览部署请检查首页、文章原链接、目录及搜索结果跳转。

| 文件 | 维护内容 |
| --- | --- |
| `build.cjs` | 生成归档入口、构建 Hugo、处理正文、按需建立搜索索引 |
| `themes/Loveit_lite/assets/css/_variables.scss` | 字体优先级、日夜配色、代码语言及高亮颜色 |
| `themes/Loveit_lite/assets/css/style.scss` | 公共布局、菜单、搜索、归档和通用图标 |
| `themes/Loveit_lite/assets/css/article.scss` | 文章、目录、表格、代码和文章图标 |
| `themes/Loveit_lite/assets/lite/site.js` | 主题切换、移动菜单、搜索和回顶 |
| `themes/Loveit_lite/assets/lite/article.js` | 目录、折叠、复制和打字效果 |

首页只引用一份站内样式和一份延迟执行的脚本。文章按需增加专用样式和脚本。图标以 SVG 遮罩嵌入样式，保留常用及已使用的图标子集。新增图标时可按已有 `.fa-*` 规则添加路径。没有字体文件或第三方图标 CDN。有可搜索文章时，搜索框获得焦点后才加载 Pagefind。停止输入 90 毫秒后执行搜索，结果按相关性陆续显示。图片与视频使用浏览器原生延迟加载，文章嵌入的外部媒体仍需要访问相应服务。

`/lite/` 仅用于带内容哈希的静态资源。请勿把固定文件名的个人资源放在此目录。搜索入口和 HTML 不使用长期不可变缓存。空站跳过索引，发布文章后自动生成 `public/_pagefind/`。项目针对简体中文单站，未集成评论系统、第三方统计、分享组件、其他搜索后端、音乐播放器、地图或图表库。

## 公开仓库检查

- 建议从本项目新建仓库，保留空的 `content/` 和通用图片。个人网站单独维护。检查 Git 提交作者、邮箱、历史版本和暂存文件。
- 检查配置、文章、代码块、图片元数据、附件、外链、头像、备案信息、统计标识及搜索引擎验证文件。只在个人部署中放回确实需要的文件。
- 不提交密钥、环境变量文件、部署平台项目关联文件、缓存、生成网页或搜索索引。已跟踪文件不会因加入忽略清单而自动移除。
- 兼容旧文章的原生 HTML 和局部样式，仅构建可信来源的内容。修改部署配置前先在预览环境核对。
- 保留 `LICENSE` 与 `LICENSE-icons.txt`。

## 来源

基于 [LoveIt](https://github.com/dillonzq/LoveIt) 0.2.10 修改，原主题采用 MIT 许可。图标取自 [Font Awesome Free 5.15.4](https://fontawesome.com/)（Fonticons, Inc.），按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 使用，选取部分 SVG 路径并转换为 CSS 遮罩。构建依赖版本见 `package-lock.json`。
