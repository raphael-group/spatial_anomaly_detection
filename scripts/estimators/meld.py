class MELDEstimator:
    """Reuse a MELD expression graph across spatial windows."""

    def __init__(self, knn=8, beta=15):
        self.knn = knn
        self.beta = beta

    def fit(self, expression):
        import meld

        self.model = meld.MELD(knn=self.knn, beta=self.beta)
        self.model.fit(expression)

    def densities(self, labels, rows):
        frame = self.model.transform(labels)
        # Select by label because the background column disappears in full windows.
        columns = list(range(1, int(labels.max()) + 1))
        return frame[columns].to_numpy()[rows]
