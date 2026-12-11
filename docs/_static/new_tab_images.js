// A click on a picture of the docs opens it in a new tab. Sphinx links only the pictures that have
// a width, so the others get a link here.
document.addEventListener("DOMContentLoaded", () => {
  document.querySelectorAll('[itemprop="articleBody"] img').forEach((img) => {
    let link = img.closest("a");
    if (!link) {
      link = document.createElement("a");
      link.href = img.src;
      img.replaceWith(link);
      link.appendChild(img);
    }
    link.target = "_blank";
    link.rel = "noopener";
  });
});
