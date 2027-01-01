import WebKit
import Foundation

guard CommandLine.arguments.count >= 3 else {
    print("Usage: swift convert_html_to_pdf.swift <input.html> <output.pdf>")
    exit(1)
}

let inputPath = CommandLine.arguments[1]
let outputPath = CommandLine.arguments[2]

let inputUrl = URL(fileURLWithPath: inputPath)
let outputUrl = URL(fileURLWithPath: outputPath)

print("Converting: \(inputPath)")
print("Target PDF: \(outputPath)")

class PDFConverter: NSObject, WKNavigationDelegate {
    var webView: WKWebView!
    var isFinished = false
    var hasError = false
    
    func start() {
        let config = WKWebViewConfiguration()
        // A4 page width at 72 dpi is 595.28 pt, height is 841.89 pt
        // Give webview comfortable width
        webView = WKWebView(frame: CGRect(x: 0, y: 0, width: 850, height: 1200), configuration: config)
        webView.navigationDelegate = self
        let readAccessDir = inputUrl.deletingLastPathComponent().deletingLastPathComponent()
        webView.loadFileURL(inputUrl, allowingReadAccessTo: readAccessDir)
    }
    
    func webView(_ webView: WKWebView, didFinish navigation: WKNavigation!) {
        print("Page DOM loaded. Waiting for MathJax and Mermaid...")
        self.checkRenderingReady(attempt: 0)
    }
    
    func webView(_ webView: WKWebView, didFail navigation: WKNavigation!, withError error: Error) {
        print("Navigation failed: \(error)")
        self.hasError = true
        self.isFinished = true
    }
    
    func checkRenderingReady(attempt: Int) {
        let js = """
        (() => {
            let mjReady = (window.MATHJAX_FINISHED === true);
            let mmReady = (window.MERMAID_FINISHED === true) || !document.querySelector('.mermaid');
            return { mj: mjReady, mm: mmReady };
        })()
        """
        
        webView.callAsyncJavaScript(js, arguments: [:], in: nil, in: .page) { result in
            var ready = false
            switch result {
            case .success(let val):
                if let dict = val as? [String: Any],
                   let mj = dict["mj"] as? Bool,
                   let mm = dict["mm"] as? Bool {
                    ready = mj && mm
                    if ready {
                        print("MathJax and Mermaid rendering verified completed at attempt \(attempt)!")
                    }
                }
            case .failure(let error):
                print("JS check error: \(error)")
            }
            
            if ready {
                DispatchQueue.main.asyncAfter(deadline: .now() + 0.8) {
                    self.createPDF()
                }
                return
            }
            
            if attempt >= 30 {
                print("Rendering check timeout reached (30s), proceeding to PDF creation...")
                self.createPDF()
                return
            }
            
            DispatchQueue.main.asyncAfter(deadline: .now() + 1.0) {
                self.checkRenderingReady(attempt: attempt + 1)
            }
        }
    }
    
    func createPDF() {
        print("Creating PDF...")
        let pdfConfig = WKPDFConfiguration()
        // Standard A4 dimensions
        // Let WKPDFConfiguration use default full page bounds or rect
        self.webView.createPDF(configuration: pdfConfig) { result in
            switch result {
            case .success(let data):
                do {
                    try data.write(to: outputUrl)
                    print("Successfully saved PDF to \(outputUrl.path) (\(data.count) bytes)")
                } catch {
                    print("Failed to write PDF: \(error)")
                    self.hasError = true
                }
            case .failure(let err):
                print("createPDF failed: \(err)")
                self.hasError = true
            }
            self.isFinished = true
        }
    }
}

let converter = PDFConverter()
converter.start()

let loop = RunLoop.main
let startTime = Date()
while !converter.isFinished && Date().timeIntervalSince(startTime) < 60.0 {
    loop.run(mode: .default, before: Date(timeIntervalSinceNow: 0.1))
}

if !converter.isFinished {
    print("Conversion timed out!")
    exit(1)
}

if converter.hasError {
    print("Conversion failed with error!")
    exit(1)
}

print("All done!")
exit(0)
