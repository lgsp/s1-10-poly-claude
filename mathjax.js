MathJax = {
  tex: {
    inlineMath: [['\\(','\\)']],
    displayMath: [['\\[','\\]']],
    packages: {'[+]': ['ams']},
    tags: 'none'
  },
  options: { skipHtmlTags: ['script','noscript','style','textarea'] },
  startup: { ready() { MathJax.startup.defaultReady(); document.getElementById('mj-veil').classList.add('out'); } }
};
