from abc import ABC, abstractmethod

class VerificationMethod(ABC):
    name: str
    category: str

    def __init__(self, settings):
        """settings: Kratos.Parameters of this method, the value of its key in 'analysis_methods'."""
        self.settings = settings

    def CheckCompatibility(self, component) -> None:
        """Raise if the method cannot be used for this component (configuration error).
        Called once before the solution loop.
        """

    @abstractmethod
    def Evaluate(self, component):
        """AnalysisResult of the current load state; RF = inf if the load state cannot cause this failure."""
        pass
