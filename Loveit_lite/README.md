## [中文版本](https://www.misaraty.com/2026-12-22_loveit_lite/)

## Loveit_lite

Loveit_lite is a lightweight Hugo template for Chinese-language blogs, based on [LoveIt](https://github.com/dillonzq/LoveIt) 0.2.10. It aims to make personal blogs easier to maintain and faster to load for readers in mainland China. It keeps the original color scheme, light and dark themes, and syntax highlighting. It also supports post archives, categories, tags, tables of contents, code copying and folding, math, and chemical equations.

### Improvements over LoveIt

- **Fewer files.** The file count in the theme directory dropped from 1712 to 28. The streamlined theme combines styles and scripts and omits the example site, unused components, and unused libraries. The full starter contains 39 files, including site configuration, build scripts, and licenses.
- **Faster page loading.** The home page loads one stylesheet and one deferred script. Only article pages load the additional styles and scripts they need. Images and embedded videos use native lazy loading.
- **System fonts.** The theme prefers Microsoft YaHei on Windows and system fonts such as PingFang SC on Apple devices. On Linux and Android, it uses available local fonts. No web fonts are downloaded.
- **Built-in icons.** Common Font Awesome icons are embedded as SVGs in the site’s CSS, eliminating separate icon requests and the need for a third-party icon CDN.
- **Full-text search.** [Pagefind](https://pagefind.app/) generates the search index during the site build. The search engine loads only when the search field gains focus. It handles rapid typing in Chinese and English and runs a search when the user confirms a Chinese IME candidate. Results appear as they arrive, ranked by relevance. Failed requests are retried once.
- **Less work for the browser.** KaTeX converts math and chemical equations to MathML at build time, so readers’ browsers don’t need to download or run KaTeX.

### Getting started

#### Create a post

Download or clone the full repository and install **Hugo Extended 0.72.0**. Git doesn’t track empty directories, so create `content/` in the project root if it’s missing. Then run the following command from the project root.

```sh
hugo new posts/first.md
```

Open the generated file at `./content/posts/first.md` and set `draft` to `false`. You can also create the file yourself using this example.

```markdown
---
title: "My First Post"
date: 2026-01-01
draft: false
categories: ["Study Notes"]
tags: ["Hugo", "Markdown"]
---

This is my first post.
```

#### Preview locally

```sh
hugo server
```

Open [http://localhost:1313/](http://localhost:1313/) and click the avatar to browse your posts. The preview refreshes automatically when you save changes. Site search, equation rendering, and inline icons require a full build.

#### Deploy to Vercel

Push the repository to GitHub, import it into Vercel, and set the directory containing [vercel.json](vercel.json) as the project root. Verify the settings below and click **Deploy**.

| Setting | Value |
| --- | --- |
| Framework preset | Hugo |
| Hugo version | `0.72.0` |
| Node.js version | `24.x` |
| Install command | `npm ci` |
| Build command | `npm run build` |
| Output directory | `public` |

### Configuration

Edit [config.toml](config.toml) in the project root.

| Section | Settings |
| --- | --- |
| Top level | `baseURL` for the site URL with a trailing `/`, `title` for the site name, and `paginate` for posts per page |
| `[author]` | `name` for the author’s name and `link` for their homepage |
| `[params]` | `description` for the site summary, `keywords` for site keywords, and `since` for the copyright start year |
| `[params]` | `avatar` for the profile image, `favicon` for the browser icon, and `images` for social sharing previews |
| `[params]` | `defaultTheme` sets the initial theme to `light`, `dark`, or `auto` |
| `[[menu.main]]` | `name` for the menu label, `url` for the destination, and `weight` for display order |
| `[params.search]` | `maxResultLength` for the maximum number of results and `snippetLength` for excerpt length |

To use your own avatar, place the image at `static/images/avatar.png`. Under `[params]`, set `avatar = "/images/avatar.png"`.

### Acknowledgments

Thanks to the original author and contributors of [LoveIt](https://github.com/dillonzq/LoveIt). Loveit_lite is based on LoveIt 0.2.10 and retains the [MIT License](LICENSE). Selected icons were adapted from [Font Awesome Free 5.15.4](https://fontawesome.com/) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [LICENSE-icons.txt](LICENSE-icons.txt) for details.
