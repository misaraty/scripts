const fs = require('node:fs')
const path = require('node:path')
const { execFileSync } = require('node:child_process')
const { parse } = require('parse5')
const katex = require('katex')
require('katex/contrib/mhchem')

const skip = new Set(['script','style','textarea','pre','code','kbd','samp','math','svg','noscript'])
const delimiters = { '$$': '$$', '$': '$', '\\(': '\\)', '\\[': '\\]' }
const escape = text => text.replaceAll('&', '&amp;').replaceAll('<', '&lt;').replaceAll('>', '&gt;')
const token = /(\$\$|\\\[|\\\(|\$)([\s\S]*?)(\$\$|\\\]|\\\)|\$)|:\(([\w -]+)\):|\[([^\[\]\n]+)\]\/\[([^\[\]\n]+)\]|\[([^\[\]\n]+)\]\^\(([^()\n]+)\)|\{\?(.)\}/g

function render(text, options) {
  let html = '', offset = 0
  for (const match of text.matchAll(token)) {
    const [raw, left, body, right, icon, top, bottom, base, ruby, literal] = match
    let value
    if (left && options['data-math'] !== 'off' && delimiters[left] === right && body.trim()) {
      try {
        value = katex.renderToString(body, {
          output: 'mathml', displayMode: left === '$$' || left === '\\[',
          trust: false, strict: false, maxSize: 50, maxExpand: 1000
        })
      } catch { continue }
    } else if (icon && options['data-icons'] !== 'false') {
      value = `<i class="${icon}" aria-hidden="true"></i>`
    } else if (top && options['data-fraction'] !== 'false') {
      value = `<sup>${escape(top)}</sup>/<sub>${escape(bottom)}</sub>`
    } else if (base && options['data-ruby'] !== 'false') {
      value = `<strong><ruby>${escape(base)}<rt>${escape(ruby)}</rt></ruby></strong>`
    } else if (literal) value = escape(literal)
    else continue
    html += escape(text.slice(offset, match.index)) + value
    offset = match.index + raw.length
  }
  return offset ? html + escape(text.slice(offset)) : null
}

function processFile(file) {
  let html = fs.readFileSync(file, 'utf8')
  if (!html.includes('id="content"')) return
  if (/<main [^>]*data-pagefind-body/.test(html)) searchable++
  const changes = []
  function visit(node, options) {
    if (skip.has(node.tagName)) return
    if (node.attrs?.some(a => a.name === 'id' && a.value === 'content')) {
      options = Object.fromEntries(node.attrs.map(a => [a.name, a.value]))
    }
    if (options && node.nodeName === '#text' && node.sourceCodeLocation) {
      const value = render(node.value, options)
      if (value !== null) changes.push({ ...node.sourceCodeLocation, value })
    }
    node.childNodes?.forEach(child => visit(child, options))
  }
  visit(parse(html, { sourceCodeLocationInfo: true }))
  if (!changes.length) return
  for (const { startOffset, endOffset, value } of changes.sort((a,b) => b.startOffset - a.startOffset)) {
    html = html.slice(0, startOffset) + value + html.slice(endOffset)
  }
  fs.writeFileSync(file, html)
}

function walk(dir) {
  for (const item of fs.readdirSync(dir, { withFileTypes: true })) {
    const file = path.join(dir, item.name)
    if (item.isDirectory()) walk(file)
    else if (item.isFile() && item.name.endsWith('.html')) processFile(file)
  }
}

async function indexSite() {
  const pagefind = await import('pagefind')
  const check = result => {
    if (result.errors.length) throw new Error(result.errors.join('\n'))
    return result
  }
  try {
    const { index } = check(await pagefind.createIndex({
      rootSelector: 'main[data-pagefind-body]',
      excludeSelectors: ['.toc', '.post-meta', '.post-footer', '.lnt', '.ln', 'annotation']
    }))
    check(await index.addDirectory({ path: 'public' }))
    const { files } = check(await index.getFiles())
    for (const file of files) {
      if (/^pagefind-(?:component-ui|modular-ui|ui|highlight)\./.test(file.path)) continue
      const dest = path.join('public/_pagefind', file.path)
      fs.mkdirSync(path.dirname(dest), { recursive: true })
      fs.writeFileSync(dest, file.content)
    }
    console.log('Pagefind', searchable)
  } finally { await pagefind.close() }
}

let searchable = 0
fs.mkdirSync('content', { recursive: true })
fs.mkdirSync('resources/lite/posts', { recursive: true })
fs.writeFileSync('resources/lite/posts/_index.md', '---\ntitle: 文章\n---\n')
const mounts = ['content', 'resources/lite'].map(source => ({ source, target: 'content' }))
fs.writeFileSync('resources/lite.json', JSON.stringify({ module: { mounts } }))
execFileSync('hugo', ['--config', 'config.toml,resources/lite.json', '--cleanDestinationDir'], { stdio: 'inherit' })
walk('public')
if (searchable) indexSite().catch(error => {
  console.error(error)
  process.exitCode = 1
})
