(() => {
  const $ = selector => document.querySelector(selector)
  const all = selector => document.querySelectorAll(selector)
  const article = $('article.single')
  const content = $('#content')
  if (!content) return

  if ($('#back') && history.length > 1) $('#back').onclick = event => {
    event.preventDefault()
    history.back()
  }

  for (const title of all('.details-summary')) {
    const panel = title.parentElement.classList
    title.tabIndex = 0
    title.setAttribute('role', 'button')
    title.setAttribute('aria-expanded', panel.contains('open'))
    title.onclick = () => title.setAttribute('aria-expanded', panel.toggle('open'))
    title.onkeydown = event => {
      if (event.key === 'Enter' || event.key === ' ') {
        event.preventDefault()
        title.click()
      }
    }
  }

  function wrap(node, className) {
    const wrapper = document.createElement('div')
    wrapper.className = className
    node.replaceWith(wrapper)
    wrapper.append(node)
    return wrapper
  }

  function button(name, icon, label) {
    const b = document.createElement('button')
    b.className = name
    b.title = label
    b.setAttribute('aria-label', label)
    const i = document.createElement('i')
    i.className = icon
    b.append(i)
    return b
  }

  async function copy(text) {
    try { await navigator.clipboard.writeText(text) }
    catch {
      const box = document.createElement('textarea')
      box.style.position = 'fixed'
      box.value = text
      document.body.append(box)
      box.select()
      try {
        if (!document.execCommand('copy')) throw new Error()
      } finally { box.remove() }
    }
  }

  for (const table of all('.content table')) wrap(table, 'table-wrapper')
  for (const block of all('.content .highlight')) {
    if (block.closest('.typeit')) continue
    const code = block.querySelector('td:last-child pre code') || block.querySelector('pre code')
    if (!code) continue
    let box = block.firstElementChild
    if (box.tagName === 'PRE') box = wrap(wrap(box, 'table-wrapper'), 'chroma')
    const header = document.createElement('div')
    header.className = 'code-header ' + code.className.toLowerCase()
    const title = button('code-title', 'arrow fas fa-chevron-right', '展开或折叠代码')
    const more = button('ellipses', 'fas fa-ellipsis-h', '展开代码')
    const limit = Number(article.dataset.lines)
    function expand(open) {
      box.classList.toggle('open', open)
      title.setAttribute('aria-expanded', open)
    }
    expand(limit < 0 || code.textContent.trimEnd().split('\n').length <= limit)
    title.onclick = more.onclick = () => expand(!box.classList.contains('open'))
    header.append(title, more)
    if (article.dataset.copy !== 'false') {
      const action = button('copy', 'far fa-copy', '复制到剪贴板')
      action.onclick = async () => {
        const source = code.cloneNode(true)
        source.querySelectorAll('.ln,.lnt').forEach(line => line.remove())
        try {
          await copy(source.textContent)
          action.firstChild.className = 'fas fa-check'
          action.classList.add('done')
        } catch {
          action.firstChild.className = 'fas fa-times'
          action.title = '请手动复制'
        }
        setTimeout(() => {
          action.firstChild.className = 'far fa-copy'
          action.title = '复制到剪贴板'
          action.classList.remove('done')
        }, 1400)
      }
      header.append(action)
    }
    box.prepend(header)
  }

  for (const heading of content.querySelectorAll(':scope > :is(h1,h2,h3,h4,h5,h6)[id]')) {
    const anchor = document.createElement('a')
    anchor.className = 'header-mark'
    anchor.href = '#' + encodeURIComponent(heading.id)
    anchor.setAttribute('aria-label', heading.textContent)
    heading.prepend(anchor)
  }

  const side = $('#toc-auto')
  const toc = $('#TableOfContents')
  if (side && toc) {
    const items = [...toc.querySelectorAll('a[href^="#"]')].map(link =>
      [link, document.getElementById(decodeURIComponent(link.hash.slice(1)))]).filter(pair => pair[1])
    let current, pending = false
    function highlight() {
      pending = false
      if (!side.contains(toc) || !items.length) return
      let target = items[0][0]
      for (const [link, heading] of items) {
        if (heading.getBoundingClientRect().top > 80) break
        target = link
      }
      if (current === target) return
      current = target
      toc.querySelectorAll('.active,.has-active').forEach(node => node.classList.remove('active', 'has-active'))
      target.classList.add('active')
      for (let node = target.parentElement; node !== toc; node = node.parentElement) {
        if (node.tagName === 'LI') node.classList.add('has-active')
      }
      const y = target.getBoundingClientRect().top - side.getBoundingClientRect().top
      if (y < 0 || y > side.clientHeight - 36) side.scrollTop += y - side.clientHeight / 2
    }
    function position() {
      const wide = matchMedia('(min-width: 961px)').matches
      const parent = wide ? $('#toc-content-auto') : $('#toc-content-static')
      if (toc.parentElement !== parent) parent.append(toc)
      side.style.maxWidth = Math.max(0, article.getBoundingClientRect().left - 20) + 'px'
      side.classList.toggle('ready', wide)
      highlight()
    }
    position()
    window.addEventListener('resize', position)
    window.addEventListener('scroll', () => {
      if (!pending) requestAnimationFrame(highlight)
      pending = true
    }, { passive: true })
  }

  content.addEventListener('copy', event => {
    const selection = getSelection()
    if (!selection.rangeCount || selection.isCollapsed || !event.clipboardData) return
    const range = selection.getRangeAt(0)
    const fragment = range.cloneContents()
    const math = fragment.querySelectorAll('math')
    const parent = selection.anchorNode.parentElement?.closest('math')
    if (!math.length && !parent) return
    const tex = node => {
      const delimiter = node.getAttribute('display') === 'block' ? '$$' : '$'
      return delimiter + (node.querySelector('annotation')?.textContent || node.textContent) + delimiter
    }
    math.forEach(node => node.replaceWith(tex(node)))
    event.clipboardData.setData('text/plain', math.length ? fragment.textContent : tex(parent))
    event.preventDefault()
  })

  const groups = new Map()
  async function type(box) {
    const walker = document.createTreeWalker(box, NodeFilter.SHOW_TEXT)
    const nodes = []
    while (walker.nextNode()) nodes.push([walker.currentNode, walker.currentNode.data])
    for (const [node] of nodes) node.data = ''
    box.classList.add('typing')
    for (const [node, text] of nodes) {
      for (const char of text) {
        node.appendData(char)
        await new Promise(resolve => setTimeout(resolve, 100))
      }
    }
    box.classList.remove('typing')
  }
  if (!matchMedia('(prefers-reduced-motion: reduce)').matches) {
    for (const box of all('.typeit')) {
      const group = box.dataset.group || box
      box.style.visibility = 'hidden'
      const ready = new Promise(resolve => {
        const observer = new IntersectionObserver(entries => {
          if (!entries[0].isIntersecting) return
          observer.disconnect()
          resolve()
        })
        observer.observe(box)
      })
      groups.set(group, Promise.all([groups.get(group), ready]).then(() => {
        box.style.visibility = ''
        return type(box)
      }))
    }
  }
})()
