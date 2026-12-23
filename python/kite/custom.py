"""
##############################################################################
#                        KITE | Release                                      #
#                                                                            #
#  Developed by: Henrique P. Veiga, Joao V. Lopes,                           #
#  Kevin J. U. Vidarte, Tatiana G. Rappoport, Aires Ferreira, 2025           #
#                                                                            #
##############################################################################
"""

class Vertex:
    def __init__(self, n_, stream_=None):
        """Tn Operator

        ``stream_`` defaults to None rather than to ``[]``: a list written as a
        default argument is built once, when the ``def`` runs, and every Vertex
        created without one would then share it. A second vertex was born
        holding the first one's operators, and ``add_operator`` on either
        appended to both -- so a custom_two vertex B silently carried the terms
        of vertex A, and the trace computed was not the one requested.
        """
        self.moment = n_
        self.stream = [] if stream_ is None else stream_

    def add_operator(self, coef_, str_):
        """coef_ * Operator -> str_"""
        self.stream.append([coef_, str_])
