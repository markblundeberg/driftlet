// <button data-copy="id">: puts that element's text on the clipboard, and says so. Where the clipboard is
// refused (a page that isn't https, some frames) it selects the text instead, for the reader to copy.
for (const button of document.querySelectorAll('button[data-copy]')) {
  const label = button.textContent;
  let timer = 0;
  button.setAttribute('aria-live', 'polite');
  button.addEventListener('click', async () => {
    const source = document.getElementById(button.dataset.copy);
    try {
      await navigator.clipboard.writeText(source.textContent);
      button.textContent = 'Copied';
    } catch {
      getSelection().selectAllChildren(source);
      button.textContent = 'Selected: now copy it';
    }
    clearTimeout(timer);
    timer = setTimeout(() => (button.textContent = label), 2500);
  });
}
