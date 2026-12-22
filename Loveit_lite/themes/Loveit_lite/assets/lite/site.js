(() => {
  const $ = selector => document.querySelector(selector)
  const body = document.body
  const mobile = $('#header-mobile')
  const menu = $('#menu-mobile')
  const toggle = $('.menu-toggle')
  const small = matchMedia('(max-width: 680px)')
  const closeSearch = []
  let engine, reload = false

  function showMenu(open) {
    toggle.classList.toggle('active', open)
    toggle.setAttribute('aria-expanded', open)
    menu.classList.toggle('active', open)
    body.classList.toggle('blur', open)
    mobile.classList.remove('away')
  }

  function closeAll() {
    closeSearch.forEach(close => close())
    showMenu(false)
  }

  toggle.onclick = () => menu.classList.contains('active') ? closeAll() : showMenu(true)
  $('#mask').onclick = closeAll
  $('.search-cancel').onclick = closeAll
  document.addEventListener('keydown', event => {
    if (event.key === 'Escape') closeAll()
  })
  small.addEventListener('change', closeAll)
  document.querySelectorAll('.theme-switch').forEach(button => {
    button.onclick = () => {
      const dark = body.getAttribute('theme') !== 'dark'
      if (dark) body.setAttribute('theme', 'dark')
      else body.removeAttribute('theme')
      try { localStorage.setItem('theme', dark ? 'dark' : 'light') } catch {}
      closeAll()
    }
  })

  function element(tag, name, text) {
    const node = document.createElement(tag)
    node.className = name
    if (text) node.textContent = text
    return node
  }

  function resultLink({ url, meta, excerpt }) {
    const link = element('a', 'suggestion')
    const dest = new URL(url, location.href)
    if (dest.origin !== location.origin) return null
    link.href = dest.href
    const summary = element('div', 'suggestion-context')
    const source = new DOMParser().parseFromString(excerpt, 'text/html')
    for (const node of source.body.childNodes) {
      if (node.nodeName === 'MARK') summary.append(element('em', '', node.textContent))
      else summary.append(node.textContent)
    }
    link.append(element('span', 'suggestion-date', meta.date),
      element('span', 'suggestion-title', meta.title || url), summary)
    return link
  }

  function timed(task) {
    let timer
    const timeout = new Promise((_, reject) => {
      timer = setTimeout(() => reject(new Error('搜索超时')), 12000)
    })
    return Promise.race([task, timeout]).finally(() => clearTimeout(timer))
  }

  async function initSearch() {
    let api
    try {
      const path = body.dataset.search
      const module = await timed(import(reload ? path + '?t=' + Date.now() : path))
      api = module.createInstance({ excerptLength: Number(body.dataset.snippet) || 30 })
      await timed(api.preload(''))
      return api
    } catch (error) {
      api?.destroy().catch(() => {})
      reload = true
      engine = null
      throw error
    }
  }

  function ready() {
    return engine ||= initSearch()
  }

  for (const mode of ['desktop', 'mobile']) {
    const header = $('#header-' + mode)
    const input = $('#search-input-' + mode)
    const output = $('#results-' + mode)
    const clear = header.querySelector('.search-clear')
    const loading = header.querySelector('.search-loading')
    let timer, version = 0, composing = false

    function reset() {
      clearTimeout(timer)
      version++
      output.replaceChildren()
      loading.style.display = 'none'
      clear.style.display = input.value ? 'block' : 'none'
    }

    closeSearch.push(() => {
      composing = false
      input.blur()
      input.value = ''
      header.classList.remove('open')
      reset()
    })
    input.onfocus = () => {
      if (body.dataset.search) ready().catch(() => {})
      header.classList.add('open')
      body.classList.add('blur')
    }
    header.querySelector('.search-toggle').onclick = () => input.focus()
    clear.onclick = () => {
      input.value = ''
      reset()
      input.focus()
    }
    function update() {
      reset()
      const query = input.value.trim()
      if (!query || composing) return
      const message = text => output.replaceChildren(element('div', 'search-empty', text))
      if (!body.dataset.search) return message('暂无可搜索的文章')
      const current = version
      const valid = () => current === version
      async function retry(task, accept = Boolean) {
        try {
          const value = await task()
          if (accept(value)) return value
        } catch (error) {
          if (!valid()) throw error
        }
        if (valid()) return task()
      }
      timer = setTimeout(async () => {
        clear.style.display = 'none'
        loading.style.display = 'block'
        try {
          const hits = await retry(async () => {
            const api = await ready()
            if (!valid()) return
            const { results } = await timed(api.search(query))
            return results
          }, rows => rows?.length)
          if (!valid()) return
          if (!hits.length) return message('没有找到结果')
          const list = element('div', 'suggestions')
          output.append(list)
          const rows = hits.slice(0, Number(body.dataset.limit) || 10)
          await Promise.allSettled(rows.map(async hit => {
            const slot = document.createTextNode('')
            list.append(slot)
            const data = await retry(() => timed(hit.data()))
            if (!valid()) return
            const link = resultLink(data)
            if (link) slot.replaceWith(link)
          }))
          if (!list.childElementCount) throw new Error()
        } catch {
          if (valid()) message('搜索索引暂不可用，请稍后重试')
        } finally {
          if (valid()) {
            loading.style.display = 'none'
            clear.style.display = 'block'
          }
        }
      }, 90)
    }
    input.addEventListener('compositionstart', () => {
      composing = true
      reset()
    })
    input.addEventListener('compositionend', () => {
      composing = false
      update()
    })
    input.oninput = update
    if (document.activeElement === input) {
      input.onfocus()
      update()
    }
    input.onkeydown = event => {
      if (composing || event.isComposing) return
      const links = [...output.querySelectorAll('a')]
      if (!links.length) return
      const active = links.findIndex(link => link.classList.contains('cursor'))
      if (event.key === 'Enter') return links[Math.max(0, active)].click()
      if (!['ArrowUp', 'ArrowDown'].includes(event.key)) return
      event.preventDefault()
      links[active]?.classList.remove('cursor')
      const step = event.key === 'ArrowUp' ? -1 : 1
      const next = active < 0 ? (step > 0 ? 0 : links.length - 1) : (active + step + links.length) % links.length
      links[next].classList.add('cursor')
      links[next].scrollIntoView({ block: 'nearest' })
    }
  }

  let previous = scrollY
  const buttons = $('#fixed-buttons')
  function scroll() {
    buttons.style.display = scrollY > 200 ? 'block' : 'none'
    if (!body.classList.contains('blur')) {
      mobile.classList.toggle('away', scrollY > 80 && scrollY > previous)
    }
    previous = scrollY
  }
  window.addEventListener('scroll', scroll, { passive: true })
  window.addEventListener('pageshow', event => {
    if (event.persisted) closeAll()
  })
  scroll()
})()
